# FlowMeta：宏基因组 & 扩增子分析一体化流水线

> 仓库：<https://github.com/SkinMicrobe/FlowMeta>
> 作者：Dongqiang Zeng
> 邮箱：interlaken@smu.edu.cn

FlowMeta 将两大类微生物组分析流程封装为统一的 Python 命令行工具：

- **`flowmeta base`**（shotgun 宏基因组）：10 步流程，覆盖 fastp → Bowtie2 → Kraken2/Bracken → 宿主分类过滤 → 分级矩阵合并。
- **`flowmeta amplicon`**（16S 扩增子）：5 步流程，覆盖 QIIME2 导入 → 质控 → 去噪 (DADA2/VSEARCH) → 物种分类 → 导出。

每个步骤写入检查点标记文件，支持断点续跑。

## 流程图

![FlowMeta 流程图](docs/FlowMeta-workflow.png)

## 亮点

- 同时支持 shotgun 宏基因组和 16S 扩增子分析。
- 自动检测单端/双端测序数据，自动选择最优 `trunc_len`。
- 支持 DADA2（ASV）和 VSEARCH（97% OTU）两种去噪方法。
- 智能检查点（shotgun 每样本 `SAMPLE.task.complete`、合并步 `step10.task.complete`；扩增子每步 `stepN.done`），支持增量运行。
- 可选共享内存缓存加速 Kraken2。
- 可配置项目前缀标识合并输出。
- 详细的逐步骤日志。

## 安装

### 方式 A：使用 environment.yml（推荐）

```bash
conda env create -f environment.yml
conda activate flowmeta
pip install flowmeta
```

### 方式 B：手动安装

```bash
conda create -n flowmeta python=3.9 -y
conda activate flowmeta

# shotgun 宏基因组工具
conda install -c bioconda fastp bowtie2 samtools kraken2 bracken -y
conda install -c conda-forge scipy pandas pigz seqkit -y

# 16S 扩增子工具 — QIIME2 + 全部插件
# 注意：q2-dada2 会自动安装 R (4.3.x) 和 dada2 R 包
conda install -c qiime2 -c conda-forge -c bioconda \
    qiime2 q2cli q2-types q2-quality-filter q2-dada2 \
    q2-feature-classifier q2-vsearch q2-taxa biom-format -y

# 安装 flowmeta
pip install flowmeta
```

### 安装后验证：DADA2 R 依赖

DADA2 需要 R 包（`dada2`、`GenomeInfoDbData`），conda 安装时可能不完整。请验证：

```bash
R -e 'library(dada2); cat("dada2 OK\n")'
```

如果报错或运行时出现 "Error matrix is NULL"：

```bash
# 修复：从 Bioconductor 重新安装 GenomeInfoDbData
R -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("GenomeInfoDbData", ask=FALSE, update=FALSE)'
```

### 验证安装

```bash
flowmeta -h
```

### 已验证的依赖版本

| 组件 | 版本 |
| --- | --- |
| Python | 3.9.x |
| R | 4.3.3 |
| QIIME2 插件 (q2-*) | 2024.5.0 |
| DADA2 (R) | 1.30.0 |
| Rcpp / RcppParallel | 1.1.0 / 5.1.9 |
| GenomeInfoDbData | 1.2.11 |

## 快速开始

### Shotgun 宏基因组 (`flowmeta base`)

```bash
# 子命令模式（推荐）
flowmeta base \
    --input_dir /mnt/data/01-raw \
    --output_dir /mnt/data/flowmeta-out \
    --db_bowtie2 /mnt/db/GRCh38_noalt_as/GRCh38_noalt_as \
    --db_kraken /mnt/db/k2ppf \
    --threads 32 \
    --project_prefix SMOOTH-

# 向后兼容模式
flowmeta_base \
    --input_dir /mnt/data/01-raw \
    --output_dir /mnt/data/flowmeta-out \
    --db_bowtie2 /mnt/db/GRCh38_noalt_as/GRCh38_noalt_as \
    --db_kraken /mnt/db/k2ppf \
    --threads 32
```

### 16S 扩增子 (`flowmeta amplicon`)

```bash
# DADA2 去噪（自动检测单/双端，自动选择 trunc_len）
flowmeta amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method dada2 \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16

# VSEARCH 去噪（97% OTU 聚类）
flowmeta amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method vsearch \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16

# 手动指定 trunc_len（0 = 自动：单端 140，双端 250）
flowmeta amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method dada2 \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16 \
    --trunc_len 200

# 也可作为独立命令使用
flowmeta_amplicon \
    --input_dir /mnt/data/16S-raw \
    --output_dir /mnt/data/16S-out \
    --method dada2 \
    --silva_db /mnt/db/silva16s/silva138_classifier.qza \
    --threads 16
```

## 参数说明

### `flowmeta base` — Shotgun 宏基因组

| 参数 | 说明 |
| --- | --- |
| `--input_dir` | 原始 FASTQ 目录，默认期望 `_1.fastq.gz` / `_2.fastq.gz` 配对。 |
| `--output_dir` | 流程工作目录，自动创建 `02-qc` 至 `08-merge`。 |
| `--db_bowtie2` | Bowtie2 索引前缀。 |
| `--db_kraken` | Kraken2 数据库目录，需含 `hash.k2d`、`opts.k2d`、`taxo.k2d`。 |
| `--threads` | 线程数（默认 32）。 |
| `--batch` | fastp/Kraken2 并行样本批次大小（默认 2）。 |
| `--fastp_retries` / `--host_retries` / `--kraken_retries` | fastp（含完整性检查）、Bowtie2 去宿主、Kraken2/Bracken 单样本失败后的重试次数（各默认 3）。 |
| `--fastp_length_required` | fastp `--length_required`，最短读长（默认 50）。 |
| `--suffix1` / `--suffix2` | 配对用的 R1 / R2 FASTQ 后缀（默认 `_1.fastq.gz` / `_2.fastq.gz`）。 |
| `--bracken_read_len` | Bracken 读长参数 `-r`（默认 150，须与库内 `database<N>mers.kmer_distrib` 匹配）。 |
| `--min_count` | Bracken 最小 read 阈值 `-t`（默认 10）。 |
| `--skip_integrity_checks` | 跳过 FASTQ 完整性检查。 |
| `--check_result` | 启用步骤 2/4 的完整性检查。 |
| `--kraken_confidence` | 向 kraken2 传递 `--confidence` 置信度阈值（0–1，默认 `0.2`；传 `0` 关闭）。修改后步骤 7 起的旧结果口径失效，需配 `--force` 重跑。 |
| `--project_prefix` | 合并输出前缀（如 `SMOOTH-`）。 |
| `--force` | 忽略检查点标记，强制重跑。 |
| `--step` | 从第 N 步开始运行（1–10）。 |
| `--step_only` | 仅执行指定步骤后退出。 |
| `--skip_host_extract` | 跳过步骤 5 的宿主 reads 导出。 |
| `--no_shm` / `--shm_path` | 控制 Kraken2 共享内存缓存。 |
| `--se` | 按单端模式处理。 |
| `--dry_run` / `--print_config` | 打印解析后的配置（`--print_config` 为 JSON）后退出，不运行。 |

### `flowmeta amplicon` — 16S 扩增子

| 参数 | 说明 |
| --- | --- |
| `--input_dir` | FASTQ 文件目录（自动检测单/双端）。 |
| `--output_dir` | 输出目录，自动创建 `02-qc` 至 `06-export`。 |
| `--method` | 去噪方法：`dada2` 或 `vsearch`（必填）。 |
| `--silva_db` | SILVA 分类器 QZA 文件路径（必填）。 |
| `--threads` | 线程数（默认 16）。 |
| `--trunc_len` | DADA2 截断长度。`0` = 自动：单端 140，双端 250（默认 0）。 |
| `--n_reads_learn` | DADA2 错误率训练所需 read 数（默认 1000000）。 |
| `--force` | 忽略步骤完成标记，强制重跑。 |

## 步骤说明

### Shotgun 宏基因组（10 步）

| Step | 目的 |
| --- | --- |
| 1 | fastp 质控与修剪 |
| 2 | fastp 结果完整性检查（需 `--check_result`） |
| 3 | Bowtie2 去宿主 |
| 4 | 去宿主 FASTQ 完整性检查（需 `--check_result`） |
| 5 | 可选：samtools 导出宿主 reads |
| 6 | 将 Kraken2 数据库拷贝到共享内存 |
| 7 | Kraken2 分类，再在含人全谱报告上跑属/种两级 Bracken（仍含人源读段）→ `06-tax/` |
| 8 | Kraken 报告验证 |
| 9 | 从报告与步骤 7 的 Bracken 表中删宿主 TaxID 行（比例重新归一到 1）→ `07-taxnh/` |
| 10 | 把 `07-taxnh` 的结果合并成分级矩阵：`kraken_count_{genus,species}`、`kraken_count_lineage`、`bracken_{count,fraction}_{genus,species}`、`diversity_{genus,species}` → `08-merge/` |

### 16S 扩增子

| Step | DADA2 | VSEARCH | 输出 |
| --- | --- | --- | --- |
| 1 | FASTQ 导入 QIIME2 | FASTQ 导入 QIIME2 | `02-qc/01-demux.qza` |
| 2 | *(跳过 — DADA2 自带质控)* | 质量过滤 (q-score) | `03-trim/03-trimmed-seqs.qza` |
| 3 | DADA2 denoise-paired/single | VSEARCH 去重 + 97% OTU | `04-denoise/06-table.qza`, `07-rep-seqs.qza` |
| 4 | 物种分类 (sklearn) | 物种分类 (sklearn) | `05-taxonomy/taxonomy.qza` |
| 5 | 导出 OTU 表 + 分类 TSV | 导出 OTU 表 + 分类 TSV | `06-export/otu_table.tsv`, `taxonomy.tsv` |

> **注意（DADA2）：** 输入 FASTQ 必须包含真实的、有变化的质量分数。质量分数全为固定值的数据（如某些 SRA 下载的全部 Q=30）会导致 DADA2 错误率估计失败。VSEARCH 不受此限制。

## 输出目录结构

### Shotgun 宏基因组

```
02-qc/            # fastp 报告与质控标记
03-hr/            # 去宿主 FASTQ
04-bam/           # Bowtie2 BAM 及统计
05-host/          # 可选的宿主 reads 导出
06-tax/           # Kraken2 报告 + 属/种 Bracken 表 + 多样性（仍含人源读段）
07-taxnh/         # 去宿主报告 + 属/种 Bracken 表（已删宿主行、比例归一）+ 多样性
08-merge/         # 合并的分级矩阵（已去宿主；见下表）
```

`08-merge/` 各表（统一布局 `name`、`taxonomy_id`、每样本一列；谱系表与多样性表首列分别为 `taxonomy` / `Sample_ID`）：

| 文件 | 内容 |
| --- | --- |
| `kraken_count_genus.txt`、`kraken_count_species.txt` | 属 / 种级 Kraken2 clade 读段数（整数；含下级分类单元，未重估）。某样本缺该级行时记 `0`。 |
| `kraken_count_lineage.txt` | 全层级谱系表（`d__…|…|s__…`，整数 clade 读段数）：各样本 `*.nohuman.kraken.mpa.std.txt` 的合并。 |
| `bracken_count_genus.txt`、`bracken_count_species.txt` | 属 / 种级 Bracken `new_est_reads`。 |
| `bracken_fraction_genus.txt`、`bracken_fraction_species.txt` | `new_est_reads` 除以该样本微生物总数（5 位小数；每列和为 1）。 |
| `diversity_genus.txt`、`diversity_species.txt` | 各样本 α 多样性指标（`Sample_ID`、`Shannon_Diversity`、……）。 |
| `step10.task.complete` | 检查点标记（带 `--project_prefix` 时为 `<prefix>step10.task.complete`）。 |

全部取自 `07-taxnh/`：宿主谱系行已删，Kraken2 计数保留原 clade 总数（谱系表中 `root` 等祖先行仍含人源读段），只有 Bracken 比例重新归一。科/目/纲等更高层级只保留在谱系表中。

### 16S 扩增子

```
02-qc/            # QIIME2 demux artifact + manifest
03-trim/          # 质量过滤后序列
04-denoise/       # Feature table + 代表性序列
05-taxonomy/      # 物种分类结果
06-export/        # otu_table.tsv + taxonomy.tsv
```

## 参考数据库

### Kraken2（shotgun）
- 官方预构建库：<https://benlangmead.github.io/aws-indexes/k2>
- 解压后指向含 `hash.k2d`、`opts.k2d`、`taxo.k2d` 的目录。

### Bowtie2（shotgun 宿主参考）
```bash
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13/GCA_000001405.28_GRCh38.p13_genomic.fna.gz
gunzip GCA_000001405.28_GRCh38.p13_genomic.fna.gz
seqkit grep -rvp "alt|PATCH" GCA_000001405.28_GRCh38.p13_genomic.fna > GRCh38_noalt.fna
bowtie2-build GRCh38_noalt.fna GRCh38_noalt_as/GRCh38_noalt_as
```

### SILVA（扩增子物种分类）
- 从 <https://www.arb-silva.de/> 下载 SILVA 参考序列和分类信息。
- 训练与当前 sklearn 版本兼容的分类器：
```bash
qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads silva-138-99-seqs.qza \
    --i-reference-taxonomy silva-138-99-tax.qza \
    --o-classifier silva138_classifier.qza
```

## Claude Code Skill

FlowMeta 内置 **Claude Code 技能**，支持通过自然语言运行两条分析流水线。安装包后执行：

```bash
flowmeta install-skill
```

该命令将技能复制到 `~/.claude/skills/flowmeta/`。然后在 Claude Code 中输入 `/flowmeta` 即可调用。示例：

- "我有一批双端 FASTQ 数据在 /data/raw，帮我跑 shotgun 宏基因组分析"
- "用 DADA2 分析 /data/16S 下的扩增子数据"
- "DADA2 报错 Error matrix is NULL，怎么解决？"

技能会引导 Claude 完成环境验证、命令构建、故障排除和结果解读。

## 打包发布

```bash
pip install build
python -m build --wheel
ls dist/
```

## 文档

- 英文主 README：[README.md](README.md)
- HTML 教程：[docs/tutorial.html](docs/tutorial.html)

## 版本更新说明

### 0.5.1

- 修复 NumPy ≥ 2 下 `Fisher's alpha` 被写成 `NA` 的问题：求解器把只含一个元素的数组传给 `math.log()`，NumPy ≥ 2 拒绝转换，步骤 9 只能写 `NA`。NumPy 1.x 下的结果不变。

### 0.5.0

- **`08-merge` 重建为分级矩阵**，统一布局：`name`、`taxonomy_id`，随后每个样本一列（样本按 id 排序）。
  - `kraken_count_genus.txt` / `kraken_count_species.txt`：Kraken2 clade 读段数（整数；含下级分类单元，未重估）。
  - `kraken_count_lineage.txt`：全层级谱系表（各样本 MPA 报告合并；取代 `1-combine_mpa_std.txt`）。
  - `bracken_count_{genus,species}.txt` / `bracken_fraction_{genus,species}.txt`：Bracken `new_est_reads` 及其样本内占比（每列和为 1）。
  - `diversity_genus.txt` / `diversity_species.txt`：α 多样性表（`Sample_ID` + 各指标一列）。
- 删除：`2-combined_bracken_results_*.txt`（`_num`/`_frac` 交错列）、`count_separated/count_data_{C,O,F,G,S}.csv`、`01-/02-<project>-diversity.*.txt`；合并步检查点改为 `step10.task.complete`（原 `step6.task.complete`）。
- 步骤 10 不再调用 `helper/kraken2otu.py`，直接读取 `07-taxnh` 的结果。已有运行目录用 `flowmeta base --step 10 --force` 即可重出 `08-merge`（不重跑 Kraken2/Bracken）。

### 0.4.0

- **输出目录改名**：`06-ku` / `07-bracken` / `08-ku2` / `09-mpa` → `06-tax` / `07-taxnh` / `08-merge`，Bracken 表与其来源的 Kraken2 报告放在同一目录。
- **Bracken 只做到属、种两级**（`SAMPLE.g.bracken`、`SAMPLE.s.bracken`），不再产出科/目级表与科/目合并矩阵。
- **Kraken2 报告是步骤 7 的断点**：已有报告直接复用，只补算缺失的 Bracken 表；`*.kraken.output.txt` 跑完后可删。
- 去掉 `--enable_bracken_step7`（步骤 7 必跑 Bracken）。步骤 9 不再运行 Bracken：只删步骤 7 表中的宿主谱系行并把比例重新归一。
- ≤ 0.3.x 的旧运行目录可原地换名：`tools/migrate_layout_v0.4.0.sh <output_dir>`（旧目录先带 sha256 清单归档）。

## 联系方式

**Dongqiang Zeng** · interlaken@smu.edu.cn

GitHub: <https://github.com/SkinMicrobe/FlowMeta>
