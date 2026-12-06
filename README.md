# vcf-DifPlot

一个用于绘制 VCF 变异位点差异图的 R 脚本工具。读取 GATK `VariantsToTable` 输出的制表符分隔文件，比较两个样本的基因型，在染色体级别可视化基因型存在差异的位置。

## 功能概览

- 比较两个样本（baseline vs comparison）的基因型差异，输入可以是 VCF 或 GATK VariantsToTable 导出的表
- 染色体级别的变异位点可视化（矩形 + 垂直线段），纯合差异与杂合差异用两种颜色区分
- 支持 PDF / PNG / JPEG / SVG 输出
- 可选生成 SNP 密度图（`--density`，脚本自绘，无需额外包）
- 支持纯合子过滤、单倍体/多倍体基因型
- 交互式参数引导模式（`-I`）
- 染色体自然排序（Chr1, Chr2, ..., Chr10, X, Y, MT），Chr1 在最上方
- 同一脚本的 VCF 模式：直接从 VCF 识别渗入片段并区分杂合/纯合（见下文「渗入片段识别」）

## 安装

### 依赖

- R >= 3.6
- R 包：
  - `ggplot2` (>= 3.4.0)
  - `optparse`
  - `data.table`
  - `R.utils`（仅在读取 gzip 压缩输入时需要）
  - `vcfR`（只在读 VCF 时加载，差异图模式不需要）
- GATK（用于将 VCF 转换为制表符分隔格式）

### 安装 R 包

```r
install.packages(c("ggplot2", "optparse", "data.table"))
install.packages("BiocManager"); BiocManager::install("vcfR")   # 读 VCF 时需要
# 可选
install.packages("R.utils")  # 用于读取 .gz 输入
```

## 读 VCF 的速度

`.vcf.gz` 默认用 vcfR 读取；基因型列在 `FORMAT` 全文件一致时用一次 `tstrsplit` 切分，开发机上的历史测量约为 2 秒/四百万条记录，`extract.gt()` 约为 16 秒。`FORMAT` 逐条变化时回退到 `extract.gt()`；`--engine datatable` 遇到逐条变化的 `FORMAT` 会自动回退到 vcfR。

未压缩 VCF 且文件大于 300 MB 时改用 `data.table::fread` 读取；`.vcf.gz` 要走上这条路径需要安装 `R.utils`（`install.packages("R.utils")`），否则 `fread()` 无法直接读 gz。

## 工作流程

### 方式一：直接读 VCF

```bash
Rscript vcf_difplot.R -i samples.vcf.gz -b sample1 -c sample2 -o variant_plot.pdf
```

给了 `-b`/`-c`（或 `-B`/`-C`）就按差异位点模式读 VCF；不给样本、改给 `--line/--parent` 则走渗入区间模式，`--mode diff|introgression` 可以强制。VCF 的基因型在这条路径上会先换算成等位基因串（`0/1` → `A/T`），`LEN_DIFF` 的口径与制表符输入一致。注意 VCF 路径默认额外应用 `FILTER=PASS`、DP/GQ 和自动深度上限；制表符路径不读取这些字段。需要让两条路径的位点集合一致时，加 `--no_pass_only --min_dp 0 --max_dp 0 --min_gq 0`。

### 方式二：先用 GATK 转表，再画

```bash
gatk VariantsToTable \
   -V input.vcf \
   -F CHROM -F POS -GF GT \
   -O output.table
```

生成的文件包含：
- `CHROM`：染色体名
- `POS`：位置
- `sampleID.GT`：每个样本的基因型列（如 `sample1.GT`、`sample2.GT`）

### 画图

```bash
Rscript vcf_difplot.R -i output.table -b sample1 -c sample2 -o variant_plot.pdf
```

## 参数完整说明

### 基本参数

| 参数 | 类型 | 默认值 | 说明 |
|------|------|--------|------|
| `-i, --input` | FILE | （必填） | 输入文件：VCF（`.vcf`/`.vcf.gz`）或 GATK VariantsToTable 导出的制表符文件 |
| `-o, --output` | FILE | `variant_plot.pdf` | 输出图文件。支持 pdf / png / jpg / svg，格式由扩展名决定 |
| `-I, --interactive` | 开关 | 关闭 | 交互式模式：逐项提示输入参数（忽略其他所有命令行参数） |

### 样本选择

每个样本（baseline 和 comparison）必须用**名称**或**列索引**二选一指定。若两者都提供，名称优先。

| 参数 | 类型 | 说明 |
|------|------|------|
| `-b, --basename` | NAME | 基线样本名（对应列头，如 `sample1`） |
| `-B, --basecol` | INT | 基线样本的 GT 列索引（1-based，**仅在 GT 列中计数**） |
| `-c, --copname` | NAME | 比对样本名 |
| `-C, --copcol` | INT | 比对样本的 GT 列索引（1-based，仅在 GT 列中计数） |

> **列索引说明**：索引只统计 GT 列，不统计 CHROM/POS。例如文件列为 `CHROM POS s1.GT s2.GT s3.GT` 时，`-B 1` 选择 `s1.GT`，`-B 2` 选择 `s2.GT`。

### 染色体与坐标

| 参数 | 类型 | 默认值 | 说明 |
|------|------|--------|------|
| `-l, --chrlength` | FILE | 自动检测 | 染色体长度文件。取前两列（CHROM, LENGTH），支持 samtools `.fai`（5 列）。分隔符自动识别（tab/逗号/分号/空格）。不提供时用每条染色体的最大观测位置 |
| `-u, --unit` | NUM | `1e6` | 位置单位除数。`1e6`=Mb，`1e3`=kb，`1`=bp |

### 基因型过滤

| 参数 | 类型 | 默认值 | 说明 |
|------|------|--------|------|
| `--baseHetcheck` | 开关 | 关闭 | 仅保留基线样本为纯合子的位点（忽略杂合位点） |
| `--copHetcheck` | 开关 | 关闭 | 仅保留比对样本为纯合子的位点 |

### 配色方案

内置 7 套科研风格配色，用 `--preset` 选择（默认 `nature`）。用 `--list_presets` 查看全部。差异位点按合子性分两类着色：纯合差异取预设的强调色（`segment`），杂合差异取预设的次色（`palettes[1]`），可用 `--homDiffColor`、`--hetDiffColor` 单独覆盖，`--diffZygosity hom|het|both` 只看某一类。

| 预设 | 风格 | 线段色 | 边框色 |
|------|------|--------|--------|
| `nature` | Nature 风：低饱和蓝灰 + 玫红强调（**默认**） | `#D1495B` | `#2B2D42` |
| `science` | Science 风：青绿到绯红，高对比 | `#C8102E` | `#1D3557` |
| `lancet` | Lancet 风：经典海军蓝 + 砖红 | `#B22222` | `#003049` |
| `okabe_ito` | Okabe-Ito 色盲友好 | `#D55E00` | `#0072B2` |
| `viridis` | Viridis 感知均匀 | `#FDE725` | `#440154` |
| `grayscale` | 灰度，适合禁止彩色的期刊 | `#B2182B` | `#333333` |
| `classic` | 旧版红色 + 浅灰 | `red` | `black` |

```bash
Rscript vcf_difplot.R -i in.table -b s1 -c s2 -o out.pdf --preset lancet
Rscript vcf_difplot.R --list_presets        # 查看所有配色
```

### 主图样式

| 参数 | 类型 | 默认值 | 说明 |
|------|------|--------|------|
| `--preset` | NAME | `nature` | 配色预设（见上表） |
| `--segmentColor` | COLOR | 取自 preset | 变异位点线段颜色，覆盖 preset；纯合差异默认继承此色 |
| `--segmentSize` | NUM | `0.05` | 变异位点线段粗细 |
| `--segmentAlpha` | NUM | `0.6` | 变异位点线段透明度（0-1，0 全透明，1 不透明） |
| `--homDiffColor` | COLOR | 继承 `--segmentColor` | 纯合差异颜色 |
| `--hetDiffColor` | COLOR | preset 次色 | 杂合差异颜色 |
| `--diffZygosity` | `both` / `hom` / `het` | `both` | 只绘制并输出某一类差异 |
| `--chrBorderColor` | COLOR | 取自 preset | 染色体矩形边框颜色，覆盖 preset |
| `--chrBorderSize` | NUM | `0.3` | 染色体矩形边框粗细 |

所有颜色参数接受大小写不敏感的 R 颜色名（如 `red`、`DarkBlue`）或 hex 代码。单独指定 `--segmentColor` / `--homDiffColor` / `--hetDiffColor` / `--chrBorderColor` 时，只覆盖该项，其余仍取 preset。

### 输出表格

| 参数 | 类型 | 默认值 | 说明 |
|------|------|--------|------|
| `--output_table` | FILE | 无 | 将差异位点及其基因型写入制表符文件，按基因组坐标排序 |
| `--table_min_len_diff` | INT | 无（保留全部） | 只写入 `LEN_DIFF >= N` 的行；`1` 剔除等长替换（SNP 与等长 indel） |

输出 6 列：`CHROM`、`POS`、`<基线样本>.GT`、`<比对样本>.GT`、`LEN_DIFF`、`DIFF_CLASS`。`DIFF_CLASS` 取 `HOM`（两样本都纯合且等位基因不同）或 `HET`（至少一方杂合）。

```tsv
CHROM	POS	sample1.GT	sample2.GT	LEN_DIFF	DIFF_CLASS
chr1	100000	A	A/T	0	HET
chr1	500000	G	T	0	HOM
chr1	1000000	GTTTTT	G	5	HOM
```

| 列 | 说明 |
|---|---|
| `<样本>.GT` | **纯合基因型折叠为单等位基因**（`A/A` → `A`，`GTTTTT\|GTTTTT` → `GTTTTT`）；杂合/多等位保留原样（`A/ATTT`） |
| `LEN_DIFF` | 两样本最长等位基因长度的绝对差值（bp）；`0` 表示等长替换 |
| `DIFF_CLASS` | `HOM` = 双样本纯合但等位基因不同；`HET` = 至少一方为杂合 |

基因型以**等位基因序列**表示（`A`、`GTTTTT`），而非 VCF 的 `0/0` 数字索引。
启用 `--baseHetcheck` / `--copHetcheck` 后两侧均为纯合子，因此 GT 列只有一个等位基因。

> **注意**：SNP 的 `LEN_DIFF` 恒为 `0`，所以对 SNP 表使用 `--table_min_len_diff 1` 会清空结果。
> 该参数只对 indel 有意义。若过滤后一条不剩，脚本会给出明确警告。

### SNP 密度图

启用 `--density` 后，除主图外额外生成一张变异密度图，输出到主图同目录，文件名为 `<主图名>_density.<ext>`（与主图同格式）。

密度图由脚本自身用 ggplot2 绘制，**不需要 CMplot 包**。

| 参数 | 类型 | 默认值 | 说明 |
|------|------|--------|------|
| `--density` | 开关 | 关闭 | 启用 SNP 密度图输出 |
| `--density_bin_size` | NUM | `1e6` | 密度计算窗口大小（bp） |
| `--density_den_col` | COLORS | 取自 preset | 密度渐变色，逗号分隔（低→高），覆盖 preset |
| `--density_dpi` | INT | `300` | 密度图输出分辨率 |
| `--density_width` | NUM | 自动（12） | 密度图宽度（英寸） |
| `--density_height` | NUM | 自动 | 密度图高度（英寸） |
| `--density_main` | TEXT | 自动生成 | 密度图标题（默认为 "SNP Density: base vs comp"） |

## 完整示例

```bash
Rscript vcf_difplot.R \
  -i variants.table \
  -b sample1 \
  -c sample2 \
  -o comparison.pdf \
  -l chr_lengths.txt \
  -u 1000000 \
  --preset nature \
  --baseHetcheck \
  --copHetcheck \
  --segmentSize 0.05 \
  --segmentAlpha 0.6 \
  --chrBorderSize 0.3 \
  --output_table positions.tsv \
  --density \
  --density_bin_size 1000000 \
  --density_dpi 300
```

## 交互式模式

```bash
Rscript vcf_difplot.R -I
```

交互式模式会逐项提示输入每个参数，必填项循环直到输入有效值，可选项按回车使用默认值。结束后会打印等价的非交互命令，方便下次直接复用。

在 Unix + bash + TTY 环境下支持 Tab 文件补全和方向键历史；其他环境（Windows、管道、CI）请直接用非交互命令行。`-I` 只用于差异位点模式，运行时忽略其他命令行参数；渗入模式请从命令行调用。

## 基因型处理规则

- 支持 `/` 和 `|` 分隔符（phased 和 unphased）
- `A/T` 与 `T|A` 视为等价（等位基因排序后比较）
- 自动过滤缺失数据（`./.`）、通配符（`*/*`）和畸形基因型（空等位基因、连续分隔符）
- **单倍体支持**：单等位基因型（如男性 chrX 的 `A`）扩展为纯合二倍体（`A/A`）后比较
- **多倍体支持**：3+ 等位基因型按等位基因集合排序后比较
- 染色体按基因组自然顺序排序（数字 → X → Y → MT → 其他）
- Y 轴反转，Chr1 显示在最上方（符合基因组浏览器习惯）

## 染色体长度文件格式

取前两列（CHROM, LENGTH），多余列忽略，因此 samtools `.fai` 可直接使用。分隔符自动识别。

**制表符分隔：**
```
chr1	248956422
chr2	242193529
```

**samtools .fai（5 列，仅前两列被使用）：**
```
chr1	248956422	112	80	81
chr2	242193529	252092603	80	81
```

**逗号分隔：**
```
chr1,248956422
chr2,242193529
```

## 输出说明

主图中：
- 每条染色体为一个水平矩形（浅灰填充）
- 基因型差异位点为垂直线段（默认 `#D1495B`，宽 0.05）
- X 轴为位置（按 `--unit` 缩放）
- Y 轴为染色体（Chr1 在顶部）

### 重叠线段自动合并

每条线段在 PDF 里都是一条独立路径。上百万个变异会产生巨大的 PDF，打开极慢。
脚本把**水平重叠的相邻线段合并成更宽的矩形**，例如三条 0.05 宽的线段分别位于
(1.00, 1.05)、(1.02, 1.07)、(1.06, 1.11)，等价于一个 (1.00, 1.11) 的矩形。

线段用 alpha 绘制，重叠处颜色会叠加变深。合并时按覆盖长度加权的平均叠加层数
计算等效不透明颜色：

```
C_out = C_seg × (1 - (1-a)^n) + C_bg × (1-a)^n
```

因此合并后的观感与原图一致，而路径数大幅下降。实测效果：

| 数据规模 | 线段数 | 合并后 | PDF 大小 |
|---|---|---|---|
| 300 万变异（全基因组） | 2,239,771 | 8,289 | 3.45 MB → 32 KB |
| 53 万 SNP（`example/snp_diff_positions.tsv`） | 531,983 | 21,159 | 453 KB → 109 KB |
| 11 万 INDEL | 112,704 | 7,404 | 354 KB → 54 KB |

53 万 SNP 一行由 3.0.1 在 12 × 7 in 图幅下测得，输入为仓库内的 `example/snp_diff_positions.tsv`；合并前的数值取自关闭合并步骤的同一版本脚本。另外两行是 3.0.1 之前版本的测量值，输入数据未随仓库提供，未按 3.0.1 重测。

`--output_table` 输出的位点表**不受合并影响**，仍然包含全部位点。

控制台输出：
- 汇总统计（总位点数、变异数、非变异数）
- 前 20 个变异位点及其基因型
- 染色体长度信息
- 线段合并统计（当发生合并时）
- 数据问题警告（位点超出染色体长度、单倍体/多倍体、重复染色体等）

启用 `--density` 时额外输出 SNP 密度图。

## 渗入片段识别与绘制（--mode introgression）

同一个脚本的第二种模式回答另一个问题：「这条染色体哪一段来自供体亲本、这一段是纯合还是杂合」。给它一个 VCF（`-i x.vcf`/`x.vcf.gz`，扩展名自动切换模式，也可用 `--mode introgression` 显式指定），它按亲本基因型挑出信息位点，把每条染色体切成「轮回亲本背景 / 杂合供体区段 / 纯合供体区段」三类并绘图；绘图沿用差异图的配色预设、线宽与版面。

差异图模式（默认，读 `gatk VariantsToTable` 的制表符文件）保持不变，两条路径共用一套绘图参数。

### 输入要求

- VCF（`.vcf` 或 `.vcf.gz`），至少包含一个检测材料和一个轮回亲本（`--parent`）
- 再提供供体亲本（`--donor`）会提高置信度：此时只有「两个亲本都纯合且等位基因不同」的位点才进入计算；只给轮回亲本时，用「该亲本纯合」的位点
- FORMAT 中带 DP、GQ 时用于逐基因型过滤；缺这两项时自动跳过对应过滤
- 多等位、Indel 默认剔除（`--allow_multi`、`--keep_indel` 可放开）
- 渗入模式按二倍体基因型计算；单倍体、多倍体或含缺失等位基因的位点记为缺失，不进入剂量

### 快速开始

```bash
# 回交渗入系：轮回亲本 RP，供体亲本 DP，BC3F2 世代
Rscript vcf_difplot.R \
  -i pop.vcf.gz --line L1,L2,L3 --parent RP --donor DP \
  --generation BC3F2 \
  -o introgression.pdf --output_table introgression.tsv

# 只给轮回亲本（单亲本模式）
Rscript vcf_difplot.R -i pop.vcf.gz --line L1 --parent RP \
  --generation F5 -o il.pdf

# 大文件用 data.table 快路径读 VCF
Rscript vcf_difplot.R -i big.vcf.gz --line L1 --parent RP --engine datatable -o il.pdf
```

### 参数

#### 样本与世代

| 参数 | 默认 | 说明 |
|---|---|---|
| `-i, --input` | 必填 | 输入 VCF（支持 `.gz`） |
| `--line` | 必填 | 检测材料名，多个用逗号分隔 |
| `-p, --parent` | 必填 | 轮回亲本名 |
| `-d, --donor` | 无 | 供体亲本名（可选，给了置信度更高） |
| `--generation` | `auto` | 世代。`auto` 由数据估计：供体携带位点中杂合与纯合的比例决定自交代数，无纯合供体位点则判为回交。也可手写 `F2`/`F5`/`BC2`/`BC3F2` |
| `--method` | `hmm` | 识别方法：`hmm`（后验解码）、`viterbi`、`window`、`run` |
| `--min_diag` | `50` | 单个株系诊断位点少于此数时给出警告 |

#### VCF 解析与过滤

| 参数 | 默认 | 说明 |
|---|---|---|
| `--engine` | `auto` | `vcfr`（默认小于 300 MB）、`datatable`、`auto` |
| `--chrom` | 全部 | 只分析指定染色体，逗号分隔 |
| `--pass_only` / `--no_pass_only` | 开 | 只保留 `FILTER=PASS` |
| `--min_qual` | `0` | 记录级 QUAL 下限 |
| `--min_gq` | `20` | 逐基因型 GQ 下限 |
| `--min_dp` / `--max_dp` | 自动 | 逐基因型深度下限与上限；默认取深度中位数的一半（限制在 5–10）与三倍（不低于 60） |
| `--max_missing` | `0.3` | 亲本样本的基因型缺失率上限；检测材料的缺失交给模型处理 |
| `--thin` | `0` | 按 bp 抽稀，保留每 N bp 一个位点 |
| `--keep_indel` / `--allow_multi` | 关 | 允许 Indel / 多等位位点 |

#### 识别方法与区段后处理

| 参数 | 默认 | 说明 |
|---|---|---|
| `--error` | 自动 | HMM 发射矩阵的基因型错误率；默认取轮回亲本的杂合判读比例（自交系本应全纯合，杂合判读即错误率） |
| `--recomb` | `1e-8` | 每 bp 的重组率（Morgan/bp，`1e-8` ≈ 1 cM/Mb）；按物种替换 |
| `--post_thresh` | `0.85` | 后验概率低于此值的位点不参与区段（仅 `hmm`） |
| `--share` | `auto` | 单亲本模式下「供体与轮回亲本携带同一等位基因」的比例。不设此项时，块内共享位点会被当成背景证据，把整块切成碎片；`auto` 从数据估计，`0` 关闭 |
| `--window` / `--win_step` | `1e6` / 同窗口 | 滑窗宽度与步长（仅 `window`） |
| `--win_lo` / `--win_hi` | `0.5` / `1.5` | 窗口平均供体剂量阈值（仅 `window`） |
| `--min_markers` | `10` | 一个区段至少需要的诊断位点数 |
| `--min_len` | `1e5` | 区段最短长度（bp） |
| `--min_density` | 自动 | 区段内每 Mb 的最少诊断位点数；默认取全基因组诊断位点密度的十分之一 |
| `--max_gap` | `1e6` | 一个区段可以跨过的最大无标记间隔（bp） |
| `--fill_gap` | 自动 | 间隔小于此长度（bp）的相邻同类区段合并成一块。默认取「同类区段之间最大的数据缺口」（上限 1 Mb）：缺口内位点稀少说明是数据空洞，可以跨过；手写 `0` 则保持原样 |

#### 输出与样式

| 参数 | 默认 | 说明 |
|---|---|---|
| `-o, --output` | `variant_plot.pdf` | 主图；格式由扩展名决定 |
| `--output_table` | 无 | 区段表（TSV） |
| `--marker_table` | 无 | 逐位点供体剂量表（TSV，列为 `SAMPLE CHROM POS DONOR_DOSE`，大） |
| `--unit` | `1e6` | x 轴单位除数 |
| `--preset` | `nature` | 配色：`nature`、`science`、`lancet`、`okabe_ito`、`viridis`、`grayscale`、`classic` |
| `--hetColor` / `--homoColor` / `--chrBorderColor` / `--chrBodyColor` | 取自 preset / `lightgray` | 单独覆盖颜色 |
| `--width` / `--height` / `--dpi` | `12` / 自动 / `300` | 图幅与分辨率 |
| `--title` | 自动 | 图标题 |
| `--list_presets` / `--version` | — | 查看配色 / 版本 |

### 输出

图中每条「检测材料 × 染色体」占一行：灰色为主体（轮回亲本背景），强调色为杂合供体区段，边框色为纯合供体区段；多样本时各样本之间画一条深色分隔线。区段表列：

| 列 | 说明 |
|---|---|
| `SAMPLE` / `CHROM` / `START` / `END` | 样本、染色体、区段起止（bp，边界取相邻标记的中点） |
| `LENGTH` | 区段长度（bp） |
| `CLASS_LABEL` | `HET`（杂合供体区段）或 `HOM`（纯合供体区段） |
| `N_MARKERS` | 支持该区段的诊断位点数 |
| `MEAN_DOSE` | 区内平均供体剂量（0/1/2 尺度） |
| `HET_FRAC` | 区内杂合位点的占比（`--fill_gap` 合并后用于判断整块以杂合还是纯合为主） |
| `MAX_POST` | 区内最大后验概率（`hmm` 方法；其余方法为空） |

### 方法说明与选型依据

四种方法（游程法、滑窗法、HMM-Viterbi、HMM-后验）的实现、转移矩阵推导、参数比较与基准结果见 [docs/introgression_methods.md](docs/introgression_methods.md)；模拟家系上的验证（含与真值的精确率 / 召回率）见 [example/README.md](example/README.md) 的「渗入区间示例」一节。

## 示例结果

`example/` 目录是一套完整的实测输出（两个样本 SNP / INDEL 差异位点图）：

| 文件 | 说明 |
|---|---|
| `snp_sampleA_vs_sampleB_homo.pdf` | SNP 差异位置图（531,983 个差异位点） |
| `snp_sampleA_vs_sampleB_homo_density.pdf` | SNP 密度图 |
| `indel_sampleA_vs_sampleB_homo.pdf` | INDEL 差异位置图（112,704 个差异位点） |
| `indel_sampleA_vs_sampleB_homo_density.pdf` | INDEL 密度图 |
| `*.png` | 上述 PDF 的 PNG 预览 |
| `snp_diff_positions.tsv` | SNP 差异位点明细（531,983 行，6 列） |
| `README.md` | 该示例的生成参数与结果说明 |

SNP 图与明细表已按 3.0.1 的 `DIFF_CLASS` 图例重新生成；INDEL 输入的中间表未保留，INDEL 图仍为 2.x 产物。

SNP 位置图预览：

![SNP 差异位置图](example/snp_sampleA_vs_sampleB_homo.png)

SNP 密度图预览：

![SNP 密度图](example/snp_sampleA_vs_sampleB_homo_density.png)

渗入片段识别示例（真实水稻标记位点上的 BC1F3 模拟家系，8 个株系，已知真值；输出在 `example/`）：

| 文件 | 说明 |
|---|---|
| `example/il_segments.pdf` / `.png` | 渗入片段图（8 株系 × 14 条染色体） |
| `example/il_segments.tsv` | 识别结果（128 段） |
| `example/il_segments.truth.tsv` | 模拟真值区段表（134 段） |
| `example/README.md` | 复现命令、模拟参数、逐株系结果与表头解释 |

模拟家系本身是本地开发样本，未随仓库提交；`example/README.md` 的命令以 `IL_FAMILY.vcf.gz` 指代该输入。

![渗入片段图](example/il_segments.png)

## 错误校验

脚本在读取数据前即完成全部参数校验，快速失败：
- ggplot2 版本检查（启动时）
- 输出格式校验（读数据前）
- 颜色与数值参数校验
- 输入文件存在性与列结构检查
- 样本名/索引解析（附清晰错误信息）
- 同一样本检测（baseline == comparison 时报错停止）
- 染色体长度文件校验（重复项、非数字、表头自动跳过）
- POS 溢出检测（变异超出染色体长度时警告）

## 注意事项

- GT 列必须命名为 `sampleID.GT` 格式
- 缺失和畸形基因型自动排除
- 图高度根据染色体数量自动调整
- gzip 输入（.gz / .bgz）需要 `R.utils` 包
- 密度图文件名固定为 `<主图名>_density.<ext>` 格式，与主图同目录同格式

## License

开源项目，可自由使用和修改。

## Contributing

欢迎提交 Issue 和 Pull Request。
