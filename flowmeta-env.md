# FlowMeta Conda 环境打包与迁移指南

## 环境概览

所有依赖均安装在 `flowmeta` conda 环境中（约 4 GB），包括：

| 类别 | 工具 |
|------|------|
| Python 核心依赖 | python 3.9, pandas, numpy, flowmeta |
| Shotgun 宏基因组 | fastp, bowtie2, samtools, kraken2, bracken, pigz, seqkit |
| 16S 扩增子 (QIIME2) | qiime2, q2cli, q2-dada2, q2-vsearch, q2-feature-classifier, q2-taxa, q2-types, q2-quality-filter, biom-format |
| R 依赖 (DADA2) | R 4.3.3, dada2 1.30.0, Rcpp, RcppParallel, GenomeInfoDbData |

---

## 1. 打包（源服务器上执行）

```bash
# 激活环境
source /home/bio/miniconda3/etc/profile.d/conda.sh
conda activate flowmeta

# 打包为 .tar.gz（conda-pack 方式，推荐）
conda install -c conda-forge conda-pack -y
conda pack -n flowmeta -o /tmp/flowmeta-env.tar.gz

# 查看打包文件大小
ls -lh /tmp/flowmeta-env.tar.gz
```

> `conda-pack` 会将整个环境打包成一个压缩文件（约 1.5-2 GB 压缩后），包含所有二进制文件和 Python/R 包。

---

## 2. 迁移到目标服务器

```bash
# 从源服务器传输到目标服务器
scp /tmp/flowmeta-env.tar.gz user@target-server:/tmp/

# 或者用 rsync（支持断点续传）
rsync -avP /tmp/flowmeta-env.tar.gz user@target-server:/tmp/
```

---

## 3. 解压安装（目标服务器上执行）

```bash
# 目标服务器需要有 miniconda3（只需 base 环境，不需要创建新环境）
# 如果没有 miniconda3，先安装：
# wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
# bash Miniconda3-latest-Linux-x86_64.sh -b -p /home/bio/miniconda3

# 创建环境目录并解压
mkdir -p /home/bio/miniconda3/envs/flowmeta
tar -xzf /tmp/flowmeta-env.tar.gz -C /home/bio/miniconda3/envs/flowmeta

# 激活环境
source /home/bio/miniconda3/etc/profile.d/conda.sh
conda activate flowmeta

# 修复 conda-pack 打包后的路径前缀
conda-unpack

# 验证所有工具
python --version          # Python 3.9.x
R --version               # R 4.3.3
fastp --version           # fastp
bowtie2 --version         # Bowtie2
kraken2 --version         # Kraken2
qiime --version           # QIIME2
flowmeta -h               # FlowMeta

# 验证 DADA2 R 包
R -e 'library(dada2); cat("dada2", as.character(packageVersion("dada2")), "\n")'

# 如果 GenomeInfoDbData 缺失（常见问题）：
R -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("GenomeInfoDbData", ask=FALSE, update=FALSE)'
```

---

## 4. 快速验证（目标服务器）

```bash
# 验证 flowmeta 可用
flowmeta -h
flowmeta base --help
flowmeta amplicon --help

# 验证 DADA2 完整流程（需要测试数据）
# flowmeta amplicon --input_dir /path/to/test-data --output_dir /path/to/test-output --method dada2 --silva_db /path/to/classifier.qza --threads 8

# 验证 VSEARCH 完整流程
# flowmeta amplicon --input_dir /path/to/test-data --output_dir /path/to/test-output --method vsearch --silva_db /path/to/classifier.qza --threads 8
```

---

## 注意事项

1. **架构兼容性**：打包的环境仅适用于相同的 Linux x86_64 架构，不支持跨平台迁移（如 Linux → macOS）。
2. **glibc 版本**：目标服务器的 glibc 版本需 >= 源服务器。可用 `ldd --version` 检查。
3. **GenomeInfoDbData**：conda-pack 可能不完整打包此 R 包。迁移后如果 DADA2 报 "Error matrix is NULL"，按上述步骤重新安装。
4. **conda 元数据损坏**：如果 `conda list` 报 `DirectoryNotACondaEnvironmentError`，不影响实际使用，是 mamba 安装导致的元数据问题。所有二进制和 R/Python 包都正常。
5. **磁盘空间**：解压后约 4 GB，确保目标路径有足够空间。
