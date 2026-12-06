# 示例输出：sampleA vs sampleB 差异位点分析

本目录是一套完整的实测输出，用来展示 `vcf_difplot.R` 在真实数据上的效果。
样品名已做脱敏处理（`sampleA` / `sampleB` / `sampleC`）。

当前 3.0.1 的 SNP 图与明细表已按新图例重新生成；INDEL 输入的中间表未保留，INDEL 图仍为 2.x 产物。

## 数据来源

| 项 | 说明 |
|---|---|
| 参考样本 | `sampleA` 的 gVCF（848 MB） |
| 联合分型结果 | `sampleA-sampleB-sampleC.{snp,indel}_clean.vcf.gz` |
| 参考基因组 | 水稻 323 v7.0（`Osativa_323_v7.0.fa`） |
| 测试文件 | `ALL.{snp,indel}.vcf.gz`（sampleB + sampleC） |

**说明**：`sampleA` 的 gVCF 全部记录为 `<NON_REF>`（无实际变异），不能直接与测试文件合并。
因此使用 `sampleA + sampleB + sampleC` 三样本联合分型（GenotypeGVCFs）的成品，
避免重复跑数小时的联合分型。

联合分型 VCF 的样本顺序：`sampleA, sampleB, sampleC`。

## 处理流程

```bash
# 1. GATK 导出制表符格式（3 样本）
gatk VariantsToTable \
  -R Osativa_323_v7.0.fa \
  -V sampleA-sampleB-sampleC.indel_clean.vcf.gz \
  -F CHROM -F POS -GF GT \
  -O indel.table

# 2. 绘图：sampleA 为基准，sampleB 为比较，双端纯合检测
Rscript vcf_difplot.R \
  -i indel.table \
  -b sampleA -c sampleB \
  -o indel_sampleA_vs_sampleB_homo.pdf \
  --baseHetcheck --copHetcheck \
  --preset nature \
  --density \
  --output_table indel.tab \
  --table_min_len_diff 1

# SNP 同理（不加 --table_min_len_diff，因为 SNP 的 LEN_DIFF 恒为 0）
```

## 结果

### SNP

| 指标 | 数值 |
|---|---|
| 输入记录 | 3,924,314 |
| 去除缺失/畸形基因型 | 3,527,734 |
| 双端纯合过滤后 | 2,768,453 |
| **差异位点** | **531,983** |
| 非差异位点 | 2,236,470 |
| 涉及染色体 | 14（Chr1–12, ChrUn, ChrSy） |
| 运行耗时 | 7.01 s / 1.25 GB |

### INDEL

| 指标 | 数值 |
|---|---|
| 输入记录 | 655,910 |
| **差异位点** | **112,704** |
| 涉及染色体 | 14 |

### INDEL 差异位点按染色体分布

| 染色体 | 差异 indel 数 |
|---|---|
| Chr1 | 10,960 |
| Chr2 | 11,633 |
| Chr3 | **27,008** |
| Chr4 | 10,303 |
| Chr5 | 11,357 |
| Chr6 | 3,874 |
| Chr7 | 6,897 |
| Chr8 | 9,628 |
| Chr9 | 2,508 |
| Chr10 | **14,819** |
| Chr11 | 1,571 |
| Chr12 | 1,890 |
| ChrSy | 87 |
| ChrUn | 169 |
| **合计** | **112,704** |

Chr3（27,008）和 Chr10（14,819）差异最集中。

## 输出文件

| 文件 | 说明 |
|---|---|
| `snp_diff_positions.tsv` | SNP 差异位点 + 基因型，531,983 行，6 列（SNP 的 LEN_DIFF 恒为 0，故未过滤） |
| `indel_sampleA_vs_sampleB_homo.pdf` | indel 差异图 |
| `indel_sampleA_vs_sampleB_homo_density.pdf` | indel 密度图 |
| `snp_sampleA_vs_sampleB_homo.pdf` | SNP 差异图 |
| `snp_sampleA_vs_sampleB_homo_density.pdf` | SNP 密度图 |
| `*.png` | 上述 PDF 的 PNG 预览 |

### snp_diff_positions.tsv 格式

```tsv
CHROM	POS	sampleA.GT	sampleB.GT	LEN_DIFF	DIFF_CLASS
Chr1	247146	A	C	0	HOM
Chr1	272773	T	C	0	HOM
Chr1	286819	C	T	0	HOM
Chr1	286822	A	G	0	HOM
Chr1	286825	G	A	0	HOM
```

| 列 | 说明 |
|---|---|
| `CHROM` | 染色体 |
| `POS` | 位置（整数，非科学计数法） |
| `sampleA.GT` | 基准样本基因型（纯合时只显示单等位基因） |
| `sampleB.GT` | 比较样本基因型（同上） |
| `LEN_DIFF` | 两样本最长等位基因长度的绝对差值（bp） |
| `DIFF_CLASS` | `HOM`（双样本纯合且不同）或 `HET`（至少一方杂合） |

**基因型格式**：纯合基因型折叠为单等位基因——`G/G` → `G`，`GTTTTT|GTTTTT` → `GTTTTT`。
杂合/多等位基因型（未启用纯合过滤时）保留完整形式如 `A/ATTT`。

**LEN_DIFF**：`abs(max(nchar(sampleA 等位基因)) - max(nchar(sampleB 等位基因)))`。杂合基因型取最长等位基因，结果与等位基因排列顺序无关。
本文件为 SNP 位点，两条等位基因等长，因此 `LEN_DIFF` 恒为 0。

SNP 图可以直接用这份明细表重绘（脚本只读取 `CHROM`、`POS` 和两个 GT 列）：

```bash
Rscript vcf_difplot.R -i example/snp_diff_positions.tsv \
  -b sampleA -c sampleB --baseHetcheck --copHetcheck \
  -o example/snp_sampleA_vs_sampleB_homo.png \
  --width 12 --height 7 --dpi 100 \
  --density --density_dpi 100 --density_height 6.3
```

indel 侧使用 `--table_min_len_diff 1`，**已剔除 853 条等长替换**（LEN_DIFF = 0），
最终 111,851 条，LEN_DIFF 范围 1–272 bp（该明细表未随示例保留）。

**LEN_DIFF 分布**（过滤后 111,851 条）：

| LEN_DIFF | 数量 | | LEN_DIFF | 数量 |
|---|---|---|---|---|
| 1 | 48,686 | | 5 | 3,276 |
| 2 | 18,489 | | 6 | 3,334 |
| 3 | 9,415 | | 7 | 2,075 |
| 4 | 6,130 | | 8 | 2,185 |

绝大多数（48,686 / 44%）是 1bp 差异。最大差异 272 bp。

## 数据校验

- `snp_diff_positions.tsv`：531,983 行，全部唯一，已排序
- SNP 与 INDEL 位点重叠数：**0**（两类变异互斥，符合预期）
- 基因型折叠：纯合基因型已折叠为单等位基因，无 `/` 或 `|` 重复
- LEN_DIFF 抽样核对：`G` vs `GTTTTT` = 5、`GA` vs `G` = 1、`A` vs `AGAC` = 3、`GAT` vs `G` = 2、58bp vs 20bp = 38
- 纯合性：抽样 20 万条基因型，homo=200000 / het=0，符合双端纯合过滤

## 复现命令

```bash
# 在分析服务器上
cd ~/vcfdiff_run
source ~/miniconda3/etc/profile.d/conda.sh && conda activate Gatk

gatk VariantsToTable -R /home/user/WorkDir/reference/Osativa_323_v7.0.fa \
  -V ~/data/TMP_VCF/sampleA-sampleB-sampleC.indel_clean.vcf.gz \
  -F CHROM -F POS -GF GT -O indel.table

Rscript vcf_difplot.R -i indel.table -b sampleA -c sampleB \
  -o indel_sampleA_vs_sampleB_homo.pdf \
  --baseHetcheck --copHetcheck --preset nature --density \
  --output_table indel.tab --table_min_len_diff 1
# 说明：indel.tab 是 --output_table 生成的位点明细表，本示例目录未保留该文件。
```

---

## 渗入区间示例（VCF 输入）

本目录同时保留渗入区间模式在模拟家系上的完整输出。模拟输入由两份水稻品种材料（下文记为 `P1` / `P2`）构建：取它们在 14 条染色体（Chr1–Chr12、ChrUn、ChrSy）上的 2,735,256 条真实 SNP 与真实亲本基因型，其中双亲纯合且不同的 293,720 个位点作为诊断位点。两份材料在 43.2% 的位点上基因型不同，不构成「渗入系 + 轮回亲本」关系，在此只作为模拟家系的亲本使用。模拟参数：

| 项目 | 取值 |
|---|---|
| 亲本（轮回亲本 / 供体） | `P1` / `P2` |
| 诊断位点（双亲纯合且不同） | 293,720 |
| 交配设计 | BC1F3：1 次回交 + 2 次自交 |
| 株系数 | 8（`L1`–`L8`） |
| 重组率 | 3e-8 Morgan/bp（3 cM/Mb，高于水稻常规 1 cM/Mb，用于产生更多断点便于比较） |
| 基因型错误率 / 缺失率 | 1% / 3% |
| 随机种子 | 2026 |
| 真值区段 | 134 段（杂合 63、纯合 71） |

模拟器未随仓库提供；本目录保留真值表、结果图与区段表。模拟家系 VCF 属于本地开发数据，未随仓库提交，命令里以 `IL_FAMILY.vcf.gz` 指代。

```bash
Rscript vcf_difplot.R \
  -i IL_FAMILY.vcf.gz \
  --line L1,L2,L3,L4,L5,L6,L7,L8 --parent P1 --donor P2 \
  --generation BC1F3 --recomb 3e-8 --method hmm \
  -o example/il_segments.pdf \
  --output_table example/il_segments.tsv
```

`--recomb 3e-8` 与模拟参数一致；取默认 `--recomb 1e-8` 时输出相同。输入共 293,720 条记录，过滤后进入计算的诊断位点 257,124 个，识别出 128 段。

世代在这里显式给出。改用 `--generation auto` 时，每个株系按自身的杂合比例单独推断设计，同一家系会得到 F5、BC1F4、BC1F3 等不同标签（单株的实现值波动），已知家系设计时直接指定更稳。

| 文件 | 内容 |
|---|---|
| `il_segments.pdf` | 区段图（矢量，8 个株系 × 14 条染色体） |
| `il_segments.png` | 同图 150 dpi 预览 |
| `il_segments.tsv` | 区段表，128 行 |
| `il_segments.truth.tsv` | 模拟真值区段表，134 行 |

```text
SAMPLE  CHROM  START  END  LENGTH  CLASS_LABEL  N_MARKERS  MEAN_DOSE  HET_FRAC  MAX_POST
```

真值表 `il_segments.truth.tsv` 的列为 `CHROM`、`START`、`END`、`CLASS`、`CLASS_LABEL`、`LINE`，可直接与区段表按株系、染色体做区间比较。

逐株系结果：

| 株系 | 区段数 | 杂合 / 纯合 | 覆盖长度（Mb） |
|---|---|---|---|
| L1 | 16 | 7 / 9 | 93.10 |
| L2 | 24 | 13 / 11 | 128.09 |
| L3 | 16 | 8 / 8 | 118.77 |
| L4 | 15 | 5 / 10 | 110.52 |
| L5 | 15 | 7 / 8 | 126.44 |
| L6 | 16 | 8 / 8 | 150.05 |
| L7 | 18 | 9 / 9 | 112.80 |
| L8 | 8 | 4 / 4 | 56.43 |

识别结果与真值逐段比较（碱基水平区间重叠，按株系分别统计后合并）：

| 类别 | 真值段数 | 预测段数 | 真值碱基（Mb） | 预测碱基（Mb） | 精确率 | 召回率 | F1 |
|---|---|---|---|---|---|---|---|
| 杂合供体区段（HET） | 63 | 61 | 282.1 | 286.6 | 0.984 | 0.9996 | 0.992 |
| 纯合供体区段（HOM） | 71 | 67 | 604.4 | 609.7 | 0.991 | 0.9998 | 0.996 |
| 两类合并 | 134 | 128 | 886.5 | 896.2 | 0.989 | 0.9998 | 0.994 |

PNG 预览由同一分析以 `-o example/il_segments.png --dpi 150` 单独渲染，图幅 12 × 40 in，1800 × 6000 px。

同一脚本的差异位点用法见上文各节；`-i x.vcf` 与 `-b/-c` 同时出现时自动按差异位点模式读取 VCF。
