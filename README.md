# PafA 同位点甘氨酸与缬氨酸替换的酶学参数比较

基于 [Markin 等的 PafA 研究](https://doi.org/10.1126/science.abf8761)，比较 410 个位点的甘氨酸与缬氨酸替换。每个位点贡献一对观测。下方图 1–4 对应论文中的图 1A–D。

| 论文面板 | 独立矢量图 | Source Data |
| --- | --- | --- |
| 1A | [催化效率分布](figures/fig01_efficiency.pdf) | [观测值](source_data/fig01_efficiency.csv) · [分位数](source_data/fig01_quantiles.csv) |
| 1B | [位点内配对分析](figures/fig02_paired_efficiency.pdf) | [配对](source_data/fig02_pairs.csv) · [检验](source_data/fig02_statistics.csv) · [测量界限](source_data/fig02_bounds.csv) |
| 1C | [次要参数比较](figures/fig03_secondary.pdf) | [配对](source_data/fig03_pairs.csv) · [Holm 校正](source_data/fig03_statistics.csv) |
| 1D | [主成分分析](figures/fig04_pca.pdf) | [得分](source_data/fig04_scores.csv) · [系数](source_data/fig04_coefficients.csv) · [方差](source_data/fig04_variance.csv) |

## 数据与代码获取

[数据说明](data/README.md)记录筛选规则和字段。可直接查看[变体表](data/pafa_variants.csv)与[位点筛选表](data/site_audit.csv)。本仓库的 MIT 许可适用于本项目原创代码，第三方数据请参考 [Fordyce Lab](https://www.fordycelab.com/data) 的来源说明。

下载仓库并解压，在根目录使用 Python 3.12.8 运行以下命令。复现原图字体需安装 Arial。首次运行自动下载[实验室固定版本数据](https://raw.githubusercontent.com/FordyceLab/data-portal/f6daac8c82df999da2c1f31d19666de31e2938bc/data.json)（约 6.2 MB），核验 SHA-256 后保存到 `data/raw/fordyce-data.json`，并生成 `data/pafa_study.csv` 等文件。也可预先将该文件按上述路径保存，之后分析可离线运行。

```powershell
python -m pip install -r requirements.txt
python -B scripts/analyze.py
```

scripts/analyze.py 负责校验、筛选、统计及导出，自动调用 scripts/figures.py。source_data/ 下同编号 CSV 对应各图，analysis_summary.json 记录实际软件版本。所有统计使用报告参数，每个位点等权。图中散点抖动使用固定种子 42，仅为减少遮挡。图内 G 表示甘氨酸替换，V 表示缬氨酸替换。

## 图注及分析依据

**[图 1　催化效率分布](figures/fig01_efficiency.pdf)**　410 个位点各贡献一个 G 和一个 V 变体。每点表示一个变体在 cMUP 底物下的报告催化效率。跨多个数量级，横轴以对数刻度呈现。箱体为第 25 至 75 百分位，中线为中位数，须线为第 5 和 95 百分位范围内的最外侧观测。范围外的点仍保留。边际分布不显示配对差异，配对分析见图 2。

**[图 2　同位点催化效率比较](figures/fig02_paired_efficiency.pdf)**　左图每点对应一个位点，虚线表示两种替换效率相等。右图按位点内 log₂(G/V) 升序排列，橙色为负、蓝色为正，零表示相等。对数比表达相对倍数并令互为倒数的变化对称。410 对的中位数为 −0.181，95% CI 为 −0.363 至 −0.081。反变换得到 G/V 为 0.882（0.777 至 0.946）。这是对数比中位数的反变换，不能由图 1 两组中位数直接相除得到。

主检验考察报告值不相等时 G 较高与 V 较高的概率是否相等。双侧精确符号检验不要求差值正态或对称，代价是不利用幅度。164 对 G 较高，229 对 V 较高，17 对报告值相同，检验 n = 393，P = 0.001217。唯一主比较不作多重校正。区间估计保留平局，检验则以非平局为条件，两者针对的量不同。假设位点近似独立，空间相关可能使不确定性被低估。结果只适用于所测可定量位点和实验条件。

界限敏感性见 fig02_bounds.csv。把上界视为从零到界限的区间，下界视为界限到正无穷的区间，仅在两区间严格分离时判方向。纳入 19 对界限记录后共 429 对，G 较高 172 对、V 较高 236 对、相等 17 对、无法判断 4 对。即使 4 对都判为 G 较高，方向计数仍以 V 较高为多。该检查不估计界限记录的效应大小，也未覆盖单侧缺测的 15 个位点。

**[图 3　三个次要参数的配对比较](figures/fig03_secondary.pdf)**　左图为周转数、米氏常数及磷酸盐抑制常数的位点内 log₂(G/V)，每个点代表一对。以主样本为基础逐项完整配对，分别为 410、410、398 对。右图的菱形为中位数，线段为逐项 95% 区间。三项次要比较构成一个检验族，双侧符号检验分别排除 9、0、9 对平局，对原始 P 值作 Holm 逐步校正以控制族错误率。区间未作同时覆盖校正。参数数值较低的生物学含义因指标而异。

图 2 和图 3 均在位点层有放回抽取同样数量的完整对，重复 20,000 次，以中位数抽样分布的第 2.5 和 97.5 百分位估计区间。依次使用种子 20261212 至 20261215。统计表中 low、high 是对数尺度区间，fold 为中位数的反变换。

**[图 4　标准化主成分分析](figures/fig04_pca.pdf)**　398 个完整位点共 796 个变体。左图为变体得分，右图为单位特征向量系数。三项参数均取 log₁₀ 后按全体入选变体的均值及样本标准差标准化，以减少偏态及单位差异影响。催化效率与周转数和米氏常数存在比值关系，避免将其重复纳入。对标准化矩阵作奇异值分解，按奇异值平方占比计算解释率，固定每个主成分绝对值最大系数为正。PC1 和 PC2 分别解释 68.3% 和 22.1% 的变异。仅作探索性描述，不将组间重叠或分离视作检验结果。

