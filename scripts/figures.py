"""Publication figures. All statistical inputs come from analyze.py."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator

BLUE, ORANGE, DARK, TEAL = '#126997','#BC510B','#172E43','#00796F'
LABELS = [r'$k_{\rm cat}$',r'$K_M$',r'$K_i$']
EFF = r'$k_{\rm cat}/K_M$ (M$^{-1}$ s$^{-1}$)'
plt.rcParams.update({'pdf.fonttype':42,'font.family':'Arial','font.size':9,'axes.labelsize':9,
                     'mathtext.fontset':'custom','mathtext.fallback':None,
                     'mathtext.rm':'Arial','mathtext.it':'Arial:italic',
                     'mathtext.bf':'Arial:bold','mathtext.bfit':'Arial:bold:italic',
                     'mathtext.sf':'Arial','mathtext.tt':'Arial','mathtext.cal':'Arial',
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#8EA0AC','axes.linewidth':.7,
                     'axes.labelcolor':DARK,'text.color':DARK,'xtick.color':DARK,
                     'ytick.color':DARK,'legend.frameon':False,'legend.fontsize':8,
                     'xtick.labelsize':8,'ytick.labelsize':8,'mathtext.default':'it'})


def head(ax,title):

    ax.text(0,1.065,title,transform=ax.transAxes,weight='bold',size=9)


def save(fig,folder,name):
    fig.savefig(folder/(name+'.pdf'),bbox_inches='tight',pad_inches=.1,
                metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)


def draw(folder,tabs,st,x,co,ev):
    folder.mkdir(exist_ok=True)
    rng = np.random.default_rng(42)
    t = tabs[0]
    fig,ax = plt.subplots(figsize=(6.6,2.85))
    ax.set_xscale('log')
    ax.grid(axis='x',which='major',color='#e2e9ed',lw=.6)
    ax.set_axisbelow(True)
    for y,arm,color,marker in [(1,'G',BLUE,'o'),(0,'V',ORANGE,'^')]:
        v = t[arm]
        ax.scatter(v,y+rng.uniform(.02,.42,len(v)),s=9,c=color,marker=marker,alpha=.44,lw=0)
        ax.boxplot(v,positions=[y-.16],widths=.20,vert=False,whis=(5,95),showfliers=False,
                   patch_artist=True,boxprops=dict(facecolor=color+'20',edgecolor=color),
                   medianprops=dict(color=DARK,lw=1.6),whiskerprops=dict(color=color),
                   capprops=dict(color=color),manage_ticks=False)
    ax.set(ylim=(-.44,1.55),yticks=[1,0],yticklabels=['Glycine (G)\nn = 410','Valine (V)\nn = 410'],
           xlabel='cMUP catalytic efficiency, '+EFF)
    ax.tick_params(axis='y',length=0,pad=9)
    ax.spines['left'].set_visible(False)
    save(fig,folder,'fig01_efficiency')

    fig,(a,b) = plt.subplots(1,2,figsize=(7,3.15),gridspec_kw={'wspace':.35})
    head(a,'Matched substitutions')
    head(b,'Within-site differences')
    lim = (180,8e6)
    a.loglog(lim,lim,'--',c='#728796',lw=.9)
    a.scatter(t.V,t.G,s=11,c=BLUE,lw=0,alpha=.55)
    a.set(xlim=lim,ylim=lim,xlabel='V   '+EFF,ylabel='G   '+EFF)
    a.set_aspect('equal',adjustable='box')
    a.set_anchor('N')
    a.text(.04,.94,'G > V',transform=a.transAxes,color=BLUE,va='top')
    a.text(.96,.05,'G < V',transform=a.transAxes,color=ORANGE,ha='right')
    s = st.loc['eff']
    v = np.sort(t.log2_G_over_V)
    b.axhline(0,ls='--',c='#728796',lw=.8)
    b.scatter(np.arange(1,len(v)+1),v,c=np.where(v<0,ORANGE,np.where(v>0,BLUE,DARK)),s=6,lw=0)
    b.set(xlim=(-5,416),xlabel='Site rank by log ratio',ylabel=r'$\log_2$ (G / V) for catalytic efficiency')
    b.text(.04,.96,f'{len(t)} pairs  ·  {int(s.ties)} ties\nMedian {s.median_log2:.2f}  (95% CI {s.low:.2f}, {s.high:.2f})\nSign test (n = {len(t)-int(s.ties)})  $P$ = {s.p:.5f}',
           transform=b.transAxes,va='top',size=8,linespacing=1.42)
    b.set_box_aspect(1)
    b.set_anchor('N')
    save(fig,folder,'fig02_paired_efficiency')

    fig,(a,b) = plt.subplots(1,2,figsize=(7,2.9),gridspec_kw={'wspace':.13,'width_ratios':[1.17,1]})
    head(a,'Paired observations')
    head(b,'Median and 95% CI')
    for ax in (a,b):
        ax.axvline(0,color='#8194A3',lw=.8,ls='--')
        ax.set(ylim=(-.48,2.58),xlabel=r'$\log_2$ (G / V)')
        ax.spines['left'].set_visible(False)
        ax.tick_params(axis='y',length=0)
    a.set_yticks([2,1,0],[lab+f'\nn = {len(tab)}' for lab,tab in zip(LABELS,tabs[1:])])
    b.set_yticks([])
    b.set_xlim(-1,.1)
    b.xaxis.set_major_locator(MultipleLocator(.25))
    for y,tab,(_,s) in zip([2,1,0],tabs[1:],st.iloc[1:].iterrows()):
        a.scatter(tab.log2_G_over_V,y+rng.uniform(-.26,.26,len(tab)),s=7,lw=0,c=TEAL,alpha=.34)
        b.plot([s.low,s.high],[y,y],lw=2,color=DARK)
        b.scatter(s.median_log2,y,marker='D',c=TEAL,s=16,zorder=3)
        base,exponent = f'{s.holm:.2e}'.split('e')
        b.text(-.95,y+.18,rf'$P_{{\rm Holm}} = {base} \times 10^{{{int(exponent)}}}$',size=8)
    save(fig,folder,'fig03_secondary')

    fig,(a,b) = plt.subplots(1,2,figsize=(7,3.1),gridspec_kw={'wspace':.28,'width_ratios':[1.3,1]})
    head(a,'Variant scores')
    head(b,'Component coefficients')
    a.axhline(0,color='#bdcbd4',lw=.7)
    a.axvline(0,color='#bdcbd4',lw=.7)
    for arm,marker,color in [('G','o',BLUE),('V','^',ORANGE)]:
        sub = x[x.arm==arm]
        a.scatter(sub.PC1,sub.PC2,marker=marker,c=color,lw=0,alpha=.48,s=11,label=f'{arm} (n = {len(sub)})')
    a.set(xlabel=f'PC1 ({ev[0]:.1%})',ylabel=f'PC2 ({ev[1]:.1%})')
    a.legend(loc='lower left',markerscale=1.6)
    b.axvline(0,color=DARK,lw=.7)
    for i,color in enumerate([DARK,TEAL]):
        b.barh(np.array([2,1,0])+.17-i*.34,co.iloc[:,i],height=.28,color=color,label=f'PC{i+1}')
    b.set(yticks=[2,1,0],yticklabels=LABELS,xlim=(-1,1),ylim=(-.78,2.5),xlabel='Eigenvector coefficient')
    b.legend(loc='upper left',borderaxespad=.1)
    b.spines['left'].set_visible(False)
    b.tick_params(axis='y',length=0)
    save(fig,folder,'fig04_pca')


