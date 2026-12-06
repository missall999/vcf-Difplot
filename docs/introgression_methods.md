# 渗入片段识别：方法、参数与比较

本文对应 `vcf_difplot.R`。目的：从 VCF 判定每条染色体上哪些区段来自供体亲本，并区分该区段是杂合还是纯合，输出区段表与染色体图。

## 1 输入与样本角色

| 角色 | 参数 | 作用 |
|---|---|---|
| 检测材料 | `--line` | 待判定基因组的株系，可给多个 |
| 轮回亲本 | `--parent` | 判定背景态的参照。位点在该亲本纯合时才可能进入计算 |
| 供体亲本 | `--donor` | 可选。给了之后，位点须满足「两个亲本都纯合且等位基因不同」 |

只给轮回亲本时，任何一个「与该亲本不同的等位基因」都记作供体等位基因；给两个亲本时，供体等位基因由供体亲本的基因型确定，位点选择更严格，误判方向的风险更低。

## 2 VCF 解析与过滤

解析层用两个已发表包：

| 环节 | 包 | 版本 | 说明 |
|---|---|---|---|
| VCF 读写与字段抽取 | `vcfR` | 1.15.0 | `read.vcfR()` 直接读 `.vcf` 与 `.vcf.gz`，`extract.gt()` 取 GT/DP/GQ；引用 Knaus & Grünwald (2017) |
| 大文件快路径 | `data.table` | 1.18.6 | `fread()` 按列选择读入，用于 300 MB 以上的 VCF；`--engine datatable` 显式启用 |

过滤分三层，参数语义与 VCFtools 的 `--minDP/--maxDP/--minGQ/--max-missing/--thin` 对齐（Danecek et al. 2011）：

1. 记录层处理 `FILTER=PASS`、`QUAL` 下限与双等位位点，默认只保留 SNP（Indel 与多等位剔除），另可按染色体取子集并做位置去重。
2. 基因型层：每个样本的 `DP`、`GQ` 低于或高于阈值时把该基因型记为缺失。
3. 位点层：亲本样本的缺失率上限 `--max_missing`；可选 `--thin` 按 bp 抽稀。检测材料的缺失不参与位点级缺失率，交给模型当作无信息观测。

默认阈值是 `--min_gq 20`、`--max_missing 0.3`、`--min_qual 0`；`--min_dp`、`--max_dp` 与 `--error` 从 VCF 本身估计（无可用 DP 时回退到 5/200，无有效亲本基因型时回退到 0.02）。这组取值与已发表渗入系过滤口径同量级，但不直接沿用任一文献：Ali et al. 2018 在水稻回交群体用碱基质量 ≥20、纯合位点 ≥3 条读支持；Guo et al. 2024 在 *Brassica oleracea* 泛基因组用 depth ≥4 与 GQ ≥5、缺失率上限 0.1。本工具按「单株 + 亲本」判定，位点层不使用 MAF——样本量为 3 时 MAF 的统计含义已失真。

## 3 诊断位点与供体剂量

对每个通过过滤的位点：

- 轮回亲本剂量 `r ∈ {0,1,2}`（ALT 拷贝数）。`r = 1` 的位点不进入计算。
- 供体等位基因：`r = 0` 时取 ALT，`r = 2` 时取 REF；两亲本模式下还要求供体亲本为该等位基因的纯合子。
- 检测材料的供体剂量 `d ∈ {0,1,2}`：供体等位基因为 ALT 时取 ALT 拷贝数，否则取 `2 − ALT 拷贝数`。基因型缺失或非二倍体时记 `NA`。

`d = 0` 为轮回亲本背景，`d = 1` 为杂合供体区段，`d = 2` 为纯合供体区段。后续四种方法都在这个 0/1/2 序列上工作。

### 3.1 单亲本模式的等位基因共享

两亲本模式下，位点在「两个亲本都纯合且不同」时才保留，因此 `d = 0` 确实意味着该处携带轮回亲本的等位基因。单亲本模式没有这层约束：只要轮回亲本纯合就保留，而供体在与轮回亲本相同的位点上同样给出 `d = 0`。

后果是块内出现大量 `d = 0`。实测材料 A（一份真实渗入系，以日本晴为参考基因组）在 Chr9 的 10–20 Mb 内，`d = 0` 占 33%，且 `d = 0` 的游程中位数为 1 个位点、90% 分位为 3 个位点——这是共享等位基因的随机散布，不是真实的亲本片段。按 `P(d = 0 | 供体) = e/2` 建模时，每个共享位点都会被读成切回背景的证据，一整块渗入因此被切成几十段。

处理办法是在发射矩阵里给这一项一个下限 `s = max(share, e/2)`：

```
             d = 0        d = 1              d = 2
状态 0    1 − e         e/2                e/2
状态 1    s             1 − s − e/2        e/2
状态 2    s             e/2                1 − s − e/2
```

`share = 0` 时退化为原来的三状态错误模型（`s = e/2`），两亲本模式走的就是这条路径。`--share auto` 时用「窗口平均剂量 ≥ 0.5」的区域估计：这些区域里的 `d = 0` 比例就是共享率。材料 A 估出 0.33，与直接统计一致。

同一个位置还会出现另一种碎片来源：块内真实杂合与噪声让逐位点类别在 2 与 1 之间抖动，后验解码逐位点取最大，1–3 个位点的抖动就把段切开。`--fill_gap` 把间隔小于阈值的相邻同类段合并成块；不同类别的边界不会被合并，块内 `HET_FRAC` 与 `MEAN_DOSE` 按实际标记剂量重新计算。

第三种碎片来自区段所在区域本身缺位点：有些区段横跨 1 Mb 却只有几百个诊断位点（重复区、比对差、深度异常），这些位点又多半是杂合判读。这里要区分两件事：杂合块与纯合块的位点密度本应相当，密度低是区域的属性，不是类别的属性。材料 A 上实测，纯合块所在区间的诊断位点密度中位数 11,350/Mb，杂合块所在区间只有 461/Mb——两者不在同一类区域里，所以低密度块应当整体降低置信度，而不是因为它是杂合块。`--min_density` 按「每 Mb 诊断位点数」设下限，作用就是挡掉这类区域里的区段。

### 3.2 参数自动判定

除 `--recomb`（物种重组率）外，影响结果的主要参数都从 VCF 本身估计，估计值在运行时打印，可用同名参数手写覆盖。

| 参数 | 估计规则 | 材料 A（单亲本） | 材料 A（含供体亲本） |
|---|---|---|---|
| `--min_dp` | 深度中位数的一半，限制在 5–10 | 7（中位 14×） | 9（中位 18×） |
| `--max_dp` | 深度中位数的三倍，不低于 60 | 60 | 60 |
| `--error` | 轮回亲本的杂合判读比例（自交系本应全纯合） | 0.100 | 0.090 |
| `--generation` | 供体位点中 `het/(het+hom)` 与各候选设计的边际分布比对 | BC1F3（0.381） | F5（0.167） |
| `--share` | 3.1 节，供体区间的 `d = 0` 比例 | 0.332 | 0（双亲本，不需要） |
| `--min_density` | 全基因组诊断位点密度的十分之一 | 648/Mb | 408/Mb |
| `--fill_gap` | 同类区段之间最大的数据缺口长度（上限 1 Mb） | 508,996 bp | 231,069 bp |

`--generation` 的匹配方式：对候选组合 `bc ∈ 0..4`、`self ∈ 0..5`，用设计算子算出「供体位点上杂合位点占比」的期望 `m_het / (m_het + m_hom)`，取与观测比值最接近的一组。纯回交设计下 `m_hom = 0`，观测到纯合供体位点时自然落到带自交的设计上。

`--fill_gap` 只跨过「数据空洞」：缺口内被成功判读的位点数少于全基因组密度对应数量的三成时，认定该缺口是测序/比对空洞而不是亲本片段，可以跨过；单亲本模式下等位基因共享也会造成空隙，此时同类区段之间的所有空隙都进入候选，取最大值。

### 3.3 自动判定的效果

| 数据 | 手写参数时的结果 | 全自动的结果 |
|---|---|---|
| 材料 A 单亲本（日本晴参考） | Chr3 两块、Chr9 一块、Chr4 一块 + 若干杂合小块，18.75 Mb | 同样 11 段、18.75 Mb（min_dp 7、max_dp 60、error 0.10、BC1F3、share 0.332、density 648、fill_gap 509 kb） |
| 材料 A 含供体亲本 | Chr3 两块、Chr9 一块、Chr4 一块，20.35 Mb | 同样 4 段、20.36 Mb（min_dp 9、max_dp 60、error 0.09、F5、density 408、fill_gap 231 kb） |

两条路径的段数与区间一致，差别只在后验阈值附近的边界位置。

## 4 四种识别方法

### 4.1 游程法（`--method run`）

逐位点取 `round(d)` 作为类别，把相邻同类位点并成区段，允许跨过短于 `--max_gap` 的无标记间隔。实现上按「类别变化 或 染色体变化 或 间隔超限」累积分段编号，再按段聚合。

不建模、不使用相邻位点相关性，只做后处理过滤（`--min_markers`、`--min_len`）。

### 4.2 滑窗法（`--method window`）

按 `--window` 宽度、`--win_step` 步长切窗，计算窗内平均供体剂量 `m`：

- `m < --win_lo`：轮回亲本背景
- `--win_lo ≤ m ≤ --win_hi`：杂合供体区段
- `m > --win_hi`：纯合供体区段

相邻同类窗口合并成区段。默认窗口 1 Mb，阈值 0.5 / 1.5。

### 4.3/4.4 三状态隐马尔可夫模型（`--method hmm`、`--method viterbi`）

隐藏状态 `S ∈ {0,1,2}` 与供体剂量同义。观测为 `d`，发射概率

```
P(d | S) = 1 − e     若 d = S
         = e / 2     若 d ≠ S
```

`e = --error`，缺失位点的发射概率取 1（不提供信息）。

转移矩阵 `T[i,j] = P(S_t = j | S_{t−1} = i)` 由交配设计直接算出，不是可调参数。做法：

1. 把两个连锁位点的基因型写成无序单倍型对。四个单倍型记作 `00` / `01` / `10` / `11`（0 = 轮回亲本等位基因，1 = 供体等位基因），共 10 种基因型，其中双杂合子保留 `00/11` 与 `01/10` 两种相位。
2. 对每种基因型写出配子分布：亲本型单倍型各 `(1−r)/2`，重组型各 `r/2`。同一基因型内两个位点均为纯合时，重组项自动并入亲本项，概率仍为 1/2 与 1/2。
3. 定义两个算子。自交算子：从同一配子池独立抽两个配子，`P({p,q}) = g_p g_q`（`p ≠ q` 时乘 2）。回交算子：与轮回亲本单倍型 `00` 组合，`P({1,q}) = g_q`。
4. 从 F1（`00/11`）出发，先做 `n` 次回交，再做 `m` 次自交，得到两位点联合分布 `J`；按剂量聚合为 3×3：`J3[i,j] = Σ J`（左位点剂量 `i`、右位点剂量 `j`）。
5. `T[i,·] = J3[i,·] / Σ_j J3[i,j]`；剂量不可达的行（例如纯回交设计下的 `2`）用边际分布填充，避免链卡死。
6. 位点间重组率由物理距离给出：`r = 0.5 (1 − e^{−2dρ})`（Haldane 作图函数，`ρ = --recomb`，`d` 为相邻位点物理距离）。转移矩阵在 `ρ` 网格上预计算 62 个点，逐位点取网格中不大于该重组率的最近点。

`--generation` 决定 `n` 与 `m`：`F2` → (0,1)，`F5` → (0,4)，`BC2` → (2,0)，`BC3F2` → (3,1)。`Fm` 表示自交 `m−1` 次（F1 为杂交当代）。

校验：`n = 0, m = 1` 时 `T` 与经典 F2 两座位基因型矩阵逐元素相同（最大绝对差 0）：

```
[ (1−r)²      2r(1−r)     r²     ]
[ r(1−r)   (1−r)²+r²   r(1−r)  ]
[ r²         2r(1−r)   (1−r)²  ]
```

`n = 1, m = 0` 时 `T[1,] = [1−r, r, 0]`、`T[2,] = [r, 1−r, 0]`，与单次回交的期望一致；边际剂量分布为 (0.5, 0.5, 0)，即纯回交设计不会产生纯合供体区段。

求解分两种：

- `viterbi`：对数域最大和路径，输出硬分类。
- `hmm`：前向-后向（逐步归一化）得到逐位点后验；后验最大者类别，最大后验低于 `--post_thresh` 的位点记为未定，不参与区段。

区段由逐位点类别合并而成：类别变化、染色体变化或相邻位点间隔超过 `--max_gap` 时断段；段边界取与相邻标记位置的中点，只有染色体末端没有下一个标记时才取染色体长度（VCF 头 `##contig` 中的 `length`，缺失时取观测最大位置）。后验未定的标记不进入类别序列，但仍保留在边界计算中。最后按 `--min_markers` 与 `--min_len` 过滤，类别 0（轮回亲本背景）不进入结果表。

## 5 基准设计

模拟器（已随 2026-12 的脚本合并一并移除，生成规则记录在此）：从 F1 起前向模拟，每次传代按 Haldane 作图函数在物理距离上抽交叉，回交与自交分别处理；随后叠加基因型错误与缺失。真值区段由模拟出的两条同源染色体祖先状态直接给出，不依赖任何识别方法。

| 情景 | 设计 | 标记/染色体 | 错误率 | 缺失率 | ρ |
|---|---|---|---|---|---|
| BC3F2_dense | BC3F2 | 3000 | 0.01 | 0.03 | 3e-8 |
| BC1F2_medium | BC1F2 | 1500 | 0.02 | 0.08 | 3e-8 |
| F2_noisy | F2 | 2000 | 0.05 | 0.15 | 3e-8 |
| F5_dense | F5 | 3000 | 0.01 | 0.03 | 3e-8 |
| BC3F2_sparse_noisy | BC3F2 | 800 | 0.03 | 0.10 | 3e-8 |

12 条染色体 × 30 Mb，每情景 4 个独立株系，随机种子 1–3。共 25 组参数 × 5 情景 × 3 种子。

指标（均按株系分别统计后合并）：

- 精确率 / 召回率 / F1：在碱基水平按区间重叠计算。F1 分「渗入 vs 背景」「杂合段」「纯合段」三个口径。
- 断点误差：真值段与同类预测段按重叠最大配对，且重叠不足两者较短者一半时不参与，取两端距离的平均。
- 综合分：`mean(F1_渗入, F1_杂合, F1_纯合)`。

## 6 结果

下表是脚本合并前用独立基准程序跑出的记录；比较程序已移除，数值保留作为默认参数的依据。

综合排序（5 情景 × 3 种子的均值；`n_pred`/`n_truth` 为每株系段数）：

| 方法 | 参数 | 综合分 | F1（渗入） | F1（杂合） | F1（纯合） | 断点误差 | n_pred / n_truth | 每株耗时 |
|---|---|---|---|---|---|---|---|---|
| hmm | err 0.01, post 0.80 | 0.994 | 0.995 | 0.992 | 0.995 | 59.3 kb | 57.3 / 58.2 | 0.34 s |
| hmm | err 0.03, post 0.80 | 0.994 | 0.995 | 0.992 | 0.995 | 58.4 kb | 57.2 / 58.2 | 0.38 s |
| viterbi | err 0.01 | 0.994 | 0.995 | 0.992 | 0.995 | 59.7 kb | 57.3 / 58.2 | 0.57 s |
| hmm | err 0.01, post 0.90 | 0.994 | 0.995 | 0.992 | 0.995 | 59.5 kb | 57.3 / 58.2 | 0.38 s |
| run | min_markers 5 | 0.978 | 0.980 | 0.977 | 0.976 | 2846 kb | 617.7 / 58.2 | 0.13 s |
| run | min_markers 10 | 0.964 | 0.966 | 0.964 | 0.961 | 2892 kb | 533.3 / 58.2 | 0.12 s |
| window | 0.5 Mb | 0.957 | 0.980 | 0.918 | 0.974 | 257 kb | 65.8 / 58.2 | 0.26 s |
| window | 1 Mb | 0.936 | 0.977 | 0.870 | 0.960 | 330 kb | 65.4 / 58.2 | 0.24 s |
| run | min_markers 20 | 0.907 | 0.922 | 0.881 | 0.920 | 3092 kb | 368.4 / 58.2 | 0.12 s |
| window | 5 Mb | 0.821 | 0.930 | 0.707 | 0.825 | 1607 kb | 53.3 / 58.2 | 0.21 s |

各情景最优配置：

| 情景 | 最优配置 | 综合分 | F1（渗入） |
|---|---|---|---|
| BC3F2_dense | hmm err 0.01 post 0.80 | 0.996 | 0.997 |
| BC1F2_medium | viterbi err 0.01 | 0.997 | 0.997 |
| F2_noisy | hmm err 0.01 post 0.80 | 0.998 | 0.999 |
| F5_dense | hmm err 0.01 post 0.80 | 0.997 | 0.999 |
| BC3F2_sparse_noisy | hmm err 0.03 post 0.80 | 0.981 | 0.982 |

按该口径可以读出的三点：

- 两种 HMM 解码在全部情景内的差距不超过 0.001，`hmm` 的后验输出多一列 `MAX_POST`，可用作区段可信度。
- 游程法的渗入/背景 F1 在 0.92–0.98，但段数约为真值的 10 倍、断点误差 2.8–3.1 Mb：单标记误判被打成一串短段，需要靠 `--min_markers` 压下去，压得越狠召回率越低。
- 滑窗法的窗口小于 1 Mb 时渗入/背景 F1 接近 0.98，但杂合/纯合分辨力随窗口变宽迅速下降（0.5 Mb 时 0.918，5 Mb 时 0.707）：窗口平均把边界两侧的两种状态拌在一起。

## 7 世代假设的敏感性

同一份模拟数据用不同 `--generation` 去调用（`hmm`，其余参数取默认）：

| 情景 | 假定世代 | F1（渗入） | F1（杂合） | F1（纯合） |
|---|---|---|---|---|
| BC3F2_sparse_noisy | F2 | 0.990 | 0.990 | 0.987 |
| BC3F2_sparse_noisy | 真实世代 | 0.990 | 0.990 | 0.987 |
| BC3F2_sparse_noisy | 纯回交 | 0.882 | 0.842 | 0.000 |
| BC3F2_sparse_noisy | F5 | 0.990 | 0.990 | 0.987 |
| BC1F2_medium | F2 | 0.997 | 0.997 | 0.996 |
| BC1F2_medium | 真实世代 | 0.997 | 0.997 | 0.996 |
| BC1F2_medium | 纯回交 | 0.917 | 0.862 | 0.000 |
| BC1F2_medium | F5 | 0.997 | 0.997 | 0.996 |

在上述模拟情景、密集标记与三位小数精度内，`F2`、`F5` 与真实世代之间的差异不可见：自交代数只影响先验与同一状态内的剂量漂移，密集标记下发射概率主导。该结果不外推到稀疏标记、其他物种或更低精度。纯回交假定会让纯合供体状态不可达，`F1（纯合）` 直接为 0，渗入/背景 F1 从 0.99 降到 0.88–0.92。使用上可确定的是：材料进过自交，就不应填 `BCn`。

## 8 选型与默认值

默认 `--method hmm`，`--error` 从轮回亲本杂合判读比例估计（无有效基因型时回退 0.02），`--post_thresh 0.85`、`--recomb 1e-8`，区段过滤取 `--min_markers 10` 与 `--min_len 1e5`、`--max_gap 1e6`。

依据：综合分 0.994 与最优网格点相同；断点误差 59 kb 与最优网格点差 1 kb；`MAX_POST` 列可用于人工复核低置信区段；单株耗时 0.34 s（约 3.6 万标记、12 条染色体）。

`viterbi` 保留为对照：指标相同、无后验，适合只要硬分类时使用。`window` 与 `run` 保留为不依赖模型的对照实现，用于检查 HMM 结果是否由模型假设造成。

## 9 与其他已发表做法

| 工具 / 方法 | 输入 | 片段判定 | 纯合/杂合 | 断点 | 本工具的取舍 |
|---|---|---|---|---|---|
| introgress (Gompert & Buerkle 2010) | 多位点基因型 | 逐位点 genomic cline | 不涉及 | 不输出 | 模型目标不同；包 2022 年已从 CRAN 归档 |
| R/qtl2 (Broman et al. 2019) | cross2 对象 + 遗传图 | 群体 HMM 基因型概率 | 是 | 需自行阈值 | 面向群体作图，单株场景文献无先例 |
| iBrowser (Aflitos et al. 2015) | VCF | 滑窗，仅取纯合 SNP | 否（显式过滤杂合） | 有 | 与本工具的 `window` 同类，且丢掉杂合信息 |
| IntroMap (Shea et al. 2017) | BAM（比对到轮回亲本参考） | 错配信号 + 滤波 + 阈值 | 否 | 有 | 需要比对文件，不做基因型判定 |
| Loter (Dias-Alves et al. 2018) | 参考单倍型 + 定相基因型 | 马赛克最短路径 | 是（来源拷贝数 0/1/2） | 需自行合并 | 方法学最接近；本工具把转移矩阵改为交配设计解析式，跳过去相位与参考面板 |
| 图形基因型（Young & Tanksley 1989；GGT、Flapjack） | 基因型矩阵 | 人工判读 | 靠人眼 | 不给出置信度 | 作为可视化概念来源 |

## 10 适用范围与限制

- 判定单元是「单株 vs 亲本」，不是群体。多个株系只共享亲本位点集，不共享状态链。
- 转移矩阵假设无干涉与单一重组率。着丝粒附近、重组热点，以及结构变异造成的局部重组率异常不建模。
- 标记密度决定断点分辨率：断点位置落在两侧标记中点之间，误差上界是相邻标记间距的一半。基准里 10 kb 间距对应 59 kb 的平均断点误差，主要来自少数稀疏区段。
- `--recomb` 需按物种给值。用默认 1e-8 处理重组率明显不同的物种时，长间隔处的转移概率会失真，表现为跨越大的无标记区间的区段被过度连接或断开。
- 亲本自身杂合、亲本间非固定差异的位点会被丢弃，不参与计算；这类位点在亲本测序深度不足时占比不低，`--max_missing` 与 `--min_gq` 放松会增加噪声位点。
- 默认只取 SNP。多等位与 Indel 的剂量换算需要额外规则，当前实现直接剔除。
- 染色体名带组装后缀时（例如 `Chr1_RagTag`），排序键从名称开头提取数字，并以染色体名作为次级排序键；早期版本会把这些名字都归到同一个键，标记表按位置跨染色体重排，区段全部被过滤掉。

## 参考文献

1. Knaus BJ, Grünwald NJ. vcfR: a package to manipulate and visualize variant call format data in R. Molecular Ecology Resources, 2017, 17(1): 44–53. doi:10.1111/1755-0998.12549
2. Danecek P, Auton A, Abecasis G, et al. The variant call format and VCFtools. Bioinformatics, 2011, 27(15): 2156–2158. doi:10.1093/bioinformatics/btr330
3. Lander ES, Green P. Construction of multilocus genetic linkage maps in humans. PNAS, 1987, 84(8): 2363–2367. doi:10.1073/pnas.84.8.2363
4. Jiang C, Zeng Z-B. Mapping quantitative trait loci with dominant and missing markers in various crosses from two inbred lines. Genetica, 1997, 101(1): 47–58. doi:10.1023/A:1018394410659
5. Broman KW, Wu H, Sen Ś, Churchill GA. R/qtl: QTL mapping in experimental crosses. Bioinformatics, 2003, 19(7): 889–890. doi:10.1093/bioinformatics/btg112
6. Broman KW, Sen Ś. A Guide to QTL Mapping with R/qtl. New York: Springer, 2009. doi:10.1007/978-0-387-92125-9
7. Broman KW, Gatti DM, Simecek P, et al. R/qtl2: software for mapping quantitative trait loci with high-dimensional data and multiparent populations. Genetics, 2019, 211(2): 495–502. doi:10.1534/genetics.118.301595
8. Young ND, Tanksley SD. Restriction fragment length polymorphism maps and the concept of graphical genotypes. Theoretical and Applied Genetics, 1989, 77(1): 95–101. doi:10.1007/BF00292322
9. van Berloo R. GGT: software for the display of graphical genotypes. Journal of Heredity, 1999, 90(2): 328–329. doi:10.1093/jhered/90.2.328
10. van Berloo R. GGT 2.0: versatile software for visualization and analysis of genetic data. Journal of Heredity, 2008, 99(2): 232–236. doi:10.1093/jhered/esm109
11. Milne I, Shaw P, Stephen G, et al. Flapjack—graphical genotype visualization. Bioinformatics, 2010, 26(24): 3133–3134. doi:10.1093/bioinformatics/btq580
12. Aflitos SA, et al. Introgression browser: high-throughput whole-genome SNP visualization. The Plant Journal, 2015, 82(1): 174–182. doi:10.1111/tpj.12800
13. Shea DJ, Shimizu M, Nishida N, et al. IntroMap: a signal analysis based method for the detection of genomic introgressions. BMC Genetics, 2017, 18: 101. doi:10.1186/s12863-017-0568-5
14. Dias-Alves T, Mairal J, Blum MGB. Loter: a software package to infer local ancestry for a wide range of species. Molecular Biology and Evolution, 2018, 35(9): 2318–2326. doi:10.1093/molbev/msy126
15. Gompert Z, Buerkle CA. introgress: a software package for mapping components of isolation in hybrids. Molecular Ecology Resources, 2010, 10(2): 378–384. doi:10.1111/j.1755-0998.2009.02733.x
16. Ali J, Aslam UM, et al. Exploiting the genomic diversity of rice (Oryza sativa L.): SNP-typing in 11 early-backcross introgression-breeding populations. Frontiers in Plant Science, 2018, 9: 849. doi:10.3389/fpls.2018.00849
17. Guo N, Wang S, Wang T, et al. A graph-based pan-genome of Brassica oleracea provides new insights into its domestication and morphotype diversification. Plant Communications, 2024, 5(2): 100791. doi:10.1016/j.xplc.2023.100791
