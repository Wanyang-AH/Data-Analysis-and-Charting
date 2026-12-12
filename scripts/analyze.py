"""Run from any directory with Python 3.12."""
import hashlib
import json
import platform
from pathlib import Path
from urllib.request import urlopen

import matplotlib
import numpy as np
import pandas as pd
import scipy
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
OUT = ROOT / 'source_data'
SEED = 20261212
NBOOT = 20000
KEYS = ['eff', 'kcat', 'KM', 'Ki']


SNAPSHOT_URL = 'https://raw.githubusercontent.com/FordyceLab/data-portal/f6daac8c82df999da2c1f31d19666de31e2938bc/data.json'
SHA256 = '0a0aadf826bb8c4fec5bdf085a58c627fad7a1ce50c05f349ebcc0ef8256dffe'


def prepare():
    path = DATA / 'raw/fordyce-data.json'
    if path.is_file():
        raw = path.read_bytes()
    else:
        print('Downloading the pinned Fordyce Lab snapshot...')
        with urlopen(SNAPSHOT_URL, timeout=90) as response:
            raw = response.read()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError('Snapshot checksum mismatch. Check data/raw/fordyce-data.json.')
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    df = pd.DataFrame(json.loads(raw))
    df.index += 1
    df = df.query("p=='Markin2021_Science' and pw=='PafA'").copy()
    df.to_csv(DATA / 'pafa_study.csv', index_label='json_record')
    selected = df[df.lig.isin(['cMUP', 'phosphate (Pi)']) &
                  df.pm.str.fullmatch(r'[A-FH-UW-Z]\d+[GV]')].copy()
    selected['key'] = selected.mt.replace({'kcat/KM': 'eff'})
    assert set(zip(selected.key, selected.lig, selected.u)) == {
        ('eff','cMUP','M-1s-1'), ('kcat','cMUP','s-1'), ('KM','cMUP','uM'),
        ('Ki','phosphate (Pi)','uM')}
    assert set(zip(selected.lib, selected.pm.str[-1])) == {('Glycine','G'),('Valine','V')}
    selected['record'] = selected.index
    selected['v'] = selected.v.astype(float)
    assert np.isfinite(selected.v).all() and selected.v.gt(0).all()
    assert set(selected.lim) == {'none', 'upper', 'lower'}
    w = selected.pivot(index='pm', columns='key', values=['v','lim','record'])
    w.columns = [f'{k}_{field}' for field,k in w.columns]
    w['site'] = w.index.str[:-1]
    w['arm'] = w.index.str[-1]
    for k in KEYS:
        w[k+'_v'] = w[k+'_v'].astype(float)
        w[k] = w[k+'_v'].where(w[k+'_lim']=='none')
    w.to_csv(DATA/'pafa_variants.csv')
    pairs = w.reset_index().pivot(index='site', columns='arm')
    pairs.columns = ['_'.join(c) for c in pairs.columns]
    pairs = pairs.sort_index(key=lambda x:x.str[1:].astype(int))
    assert pairs.index.str[1:].is_unique
    pairs['status'] = np.select([pairs[['pm_G','pm_V']].isna().any(axis=1),
                                 pairs[['eff_G','eff_V']].isna().any(axis=1)],
                                ['unpaired','bounded'], default='included')
    assert pairs.status.value_counts().to_dict()=={'included':410,'bounded':19,'unpaired':15}
    pairs.to_csv(DATA/'site_audit.csv')
    return pairs


def bounds(pairs):
    b = pairs.query("status!='unpaired'").copy()
    for arm in 'GV':
        val,lim = b['eff_v_'+arm], b['eff_lim_'+arm]
        assert lim.notna().all()
        b['low_'+arm] = val.mask(lim=='upper', 0)
        b['high_'+arm] = val.mask(lim=='lower', np.inf)
    b['direction'] = np.select([b.low_G>b.high_V, b.high_G<b.low_V,
                                b.eff_G==b.eff_V], ['G>V','G<V','tie'], default='unknown')
    b[['pm_G','pm_V','eff_v_G','eff_lim_G','eff_v_V','eff_lim_V','status',
       'direction']].to_csv(OUT/'fig02_bounds.csv',index=True)
    return b.direction.value_counts().to_dict()


def compare(d, key, seed):
    t = d[['pm_G','pm_V',key+'_G',key+'_V']].dropna().copy()
    t['measure'] = key
    t = t.rename(columns={key+'_G':'G',key+'_V':'V'})
    t['log2_G_over_V'] = np.log2(t.G/t.V)
    x = t.log2_G_over_V.to_numpy()
    pos,neg = int(sum(x>0)),int(sum(x<0))
    p = binomtest(pos,pos+neg).pvalue
    rng = np.random.default_rng(seed)
    med = np.concatenate([np.median(rng.choice(x,(500,len(x))),axis=1)
                          for _ in range(NBOOT//500)])
    lo,hi = np.quantile(med,[.025,.975])
    result = dict(measure=key,n=len(x),G_higher=pos,V_higher=neg,ties=len(x)-pos-neg,
                  median_log2=np.median(x),low=lo,high=hi,fold=2**np.median(x),
                  p=p,seed=seed)
    return t,result


def pca(d):
    cols = [k+'_'+a for k in KEYS[1:] for a in 'GV']
    complete = d.dropna(subset=cols)
    x = pd.concat([complete[['pm_'+a]+[k+'_'+a for k in KEYS[1:]]]
                   .set_axis(['variant']+KEYS[1:],axis=1).assign(arm=a) for a in 'GV'])
    assert len(x)==796
    log = np.log10(x[KEYS[1:]])
    z = (log-log.mean())/log.std()
    _,s,v = np.linalg.svd(z.to_numpy(),full_matrices=False)
    v *= np.sign(v[np.arange(3),np.abs(v).argmax(axis=1)])[:,None]
    scores = z.to_numpy() @ v.T
    assert np.allclose(scores @ v,z) and np.allclose(v@v.T,np.eye(3))
    pcs = ['PC1','PC2','PC3']
    x[pcs] = scores
    ev = s**2/(s**2).sum()
    co = pd.DataFrame(v.T,index=log.columns,columns=pcs)
    co['mean_log10'],co['sd_log10'] = log.mean(),log.std()
    x.to_csv(OUT/'fig04_scores.csv')
    co.to_csv(OUT/'fig04_coefficients.csv',index_label='measure')
    pd.Series(ev,index=pcs,name='fraction').to_csv(OUT/'fig04_variance.csv',index_label='PC')
    return x,co,ev


def main():
    OUT.mkdir(exist_ok=True)
    pairs = prepare()
    d = pairs.query("status=='included'")
    counts = bounds(pairs)
    tabs,stats = zip(*(compare(d,k,SEED+i) for i,k in enumerate(KEYS)))
    st = pd.DataFrame(stats).set_index('measure')
    p = st.p.iloc[1:].sort_values()
    st['holm'] = (p*np.arange(3,0,-1)).cummax().clip(upper=1)
    st.iloc[:1].to_csv(OUT/'fig02_statistics.csv')
    st.iloc[1:].to_csv(OUT/'fig03_statistics.csv')
    tabs[0].to_csv(OUT/'fig02_pairs.csv')
    pd.concat(tabs[1:]).to_csv(OUT/'fig03_pairs.csv')
    dist = tabs[0][['pm_G','pm_V','G','V']]
    dist.to_csv(OUT/'fig01_efficiency.csv')
    dist[['G','V']].quantile([.25,.5,.75]).to_csv(OUT/'fig01_quantiles.csv',index_label='quantile')
    x,co,ev = pca(d)
    summary = dict(versions=dict(python=platform.python_version(),numpy=np.__version__,
                   pandas=pd.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),
                   bootstrap=NBOOT,all_paired_directions=counts,pca_sites=len(x)//2)
    (OUT/'analysis_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    print(st.to_string(),counts,ev,sep='\n')
    from figures import draw
    draw(ROOT/'figures',tabs,st,x,co,ev)


if __name__ == '__main__':
    main()

