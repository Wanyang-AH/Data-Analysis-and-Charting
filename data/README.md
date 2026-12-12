# PafA 数据来源与筛选台账

Markin 等，2021，Science，Revealing enzyme functional architecture via high-throughput microfluidic enzyme kinetics。[论文](https://doi.org/10.1126/science.abf8761) · [Fordyce 实验室数据门户](https://www.fordycelab.com/data) · [门户机器可读快照来源](https://raw.githubusercontent.com/FordyceLab/data-portal/f6daac8c82df999da2c1f31d19666de31e2938bc/data.json)

首次运行后，raw/fordyce-data.json 保存本次取得的门户原始响应，6,206,528 字节，SHA-256 为 0a0aadf826bb8c4fec5bdf085a58c627fad7a1ce50c05f349ebcc0ef8256dffe。门户会更新，以本地快照为准。这是实验室发布的参数汇总，不能据此复原单次实验的原始信号或重复间变异。

## 对应关系

- pafa_study.csv 从门户 25,261 行中按 p = Markin2021_Science 和 pw = PafA 提取 7,155 条参数记录。json_record 是 JSON 数组从 1 开始的记录序号。pm 为变体，lib 为替换库，lig 为配体，mt 为测量指标，v 和 u 为值和单位。pv 是门户字段，不用于本项目检验。
- pafa_variants.csv 共 873 个单替换变体。保留原氨基酸非 G、非 V 且目标为 G 或 V 的记录，排除野生型、其他替换和复合变体。site 为原氨基酸及序号，arm 为目标残基。指标后缀 _record 回溯原始记录，_v 是门户报告值或界限，_lim 为 none（定量）、upper（上界）或 lower（下界），空白表示该项无记录。无后缀的分析值只含正的定量值。
- eff 是 cMUP 的报告催化效率（M⁻¹ s⁻¹），kcat 是周转数（s⁻¹），KM 是米氏常数（μM），Ki 是无机磷酸盐的抑制常数（μM）。使用报告值，避免以已舍入的组成项重算。不同配体的同名指标不混用。
- site_audit.csv 每行一个候选位点。原研究门户的 1,042 条 cMUP 效率记录含对照等，不能当作突变体样本量。筛选后 444 个候选位点中，15 个缺一侧，19 个至少一侧为界限，410 个有两侧定量值。分析单位为位点，配对消除位置构成差异，不能消除空间邻近引起的相关性。
- 主样本 820 个变体中，806 个三项次要指标完整。要求 G、V 同时完整后剩 398 对（796 个变体），PCA 据此保持两组位点构成一致。所有筛选均不插补，不删除极端定量值。

