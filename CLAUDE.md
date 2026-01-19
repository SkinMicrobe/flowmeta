# FlowMeta - 宏基因组学分析流水线

## 变更记录 (Changelog)

### 2026-01-19
- 初始化项目架构文档
- 完成代码结构分析
- 生成模块索引和覆盖率报告

---

## 项目愿景

FlowMeta 是一个端到端的宏基因组学分析流水线（Metagenomic Pipeline），将 10 个处理步骤封装为单个 Python 命令。该项目旨在为微生物组、环境或任何宏基因组学研究提供自动化、可恢复的分析工作流，支持从原始 FASTQ 文件到最终 OTU/MPA 矩阵的完整分析流程。

**核心特性：**
- 端到端编排：fastp -> Bowtie2 -> Kraken2/Bracken -> 宿主分类过滤 -> 最终矩阵合并
- 智能检查点：使用 `*.task.complete` 标记支持增量运行和断点续跑
- 共享内存缓存：可选的 Kraken2 数据库共享内存缓存以加速分类
- 可配置项目前缀：支持多项目合并输出
- 详细的每步骤日志记录

**仓库地址：** https://github.com/SkinMicrobe/FlowMeta

**作者：** Dongqiang Zeng (interlaken@smu.edu.cn)
**所属机构：** 南方医科大学 (Southern Medical University)
**当前版本：** 0.1.5

---

## 架构总览

FlowMeta 采用模块化 Python 包结构，将流水线拆分为独立的步骤模块（steps）、工具模块（utils）和辅助脚本（helper），通过 CLI 接口统一调度。

### 技术栈
- **语言：** Python 3.8+
- **核心依赖：** numpy, pandas
- **外部工具依赖：** fastp, bowtie2, samtools, kraken2, bracken, pigz, seqkit
- **包管理：** setuptools, wheel
- **环境管理：** conda (bioconda, conda-forge)

### 设计模式
- **命令模式：** 每个流水线步骤封装为独立模块
- **检查点模式：** 使用 `.task.complete` 文件标记完成状态
- **重试机制：** 关键步骤支持配置重试次数
- **可选依赖：** Step 6 合并步骤需要 pandas/numpy，其他步骤可独立运行

---

## 模块结构图

```mermaid
graph TD
    A["FlowMeta (根)"] --> B["flowmeta/"]
    B --> C["steps/"]
    B --> D["utils/"]
    B --> E["helper/"]
    B --> F["cli.py"]
    B --> G["flowmeta_base.py"]

    C --> C1["step1_qc.py"]
    C --> C2["step2_remove_host.py"]
    C --> C3["step3_extract_host.py"]
    C --> C4["step4_kraken_bracken.py"]
    C --> C5["step5_remove_host_counts.py"]
    C --> C6["step6_merge_results.py"]

    D --> D1["logger.py"]
    D --> D2["check_files.py"]

    E --> E1["alpha_diversity.py"]
    E --> E2["beta_diversity.py"]
    E --> E3["combine_bracken_outputs.py"]
    E --> E4["combine_mpa.py"]
    E --> E5["kreport2mpa.py"]
    E --> E6["kraken2otu.py"]

    click B "./flowmeta/CLAUDE.md" "查看 flowmeta 模块文档"
```

---

## 模块索引

| 模块路径 | 职责描述 | 入口文件 | 测试 |
|---------|---------|---------|------|
| `flowmeta/` | 核心包，包含流水线编排逻辑 | `__init__.py`, `flowmeta_base.py` | 无 |
| `flowmeta/steps/` | 流水线各步骤实现模块 | `__init__.py`, `step*.py` | 无 |
| `flowmeta/utils/` | 日志、文件检查等工具函数 | `__init__.py`, `logger.py`, `check_files.py` | 无 |
| `flowmeta/helper/` | 数据处理辅助脚本（多样性分析、格式转换等） | `__init__.py`, `*.py` | 无 |
| `docs/` | 项目文档和教程 | `tutorial.html`, `flowmeta.png` | N/A |

---

## 运行与开发

### 安装

```bash
# 创建 conda 环境
conda create -n flowmeta python=3.8 -y
conda activate flowmeta

# 安装外部依赖
conda install -c bioconda fastp bowtie2 samtools kraken2 bracken -y
conda install -c conda-forge scipy pandas pigz seqkit -y

# 安装 flowmeta 包
pip install flowmeta
# 或从本地构建
pip install dist/flowmeta-0.1.5-py3-none-any.whl
```

### 快速启动

```bash
flowmeta_base \
    --input_dir /mnt/data/01-raw \
    --output_dir /mnt/data/flowmeta-out \
    --db_bowtie2 /mnt/db/GRCh38_noalt_as/GRCh38_noalt_as \
    --db_kraken /mnt/db/k2ppf \
    --threads 8 \
    --project_prefix SMOOTH-
```

### 开发模式

```bash
# 克隆仓库
git clone https://github.com/SkinMicrobe/FlowMeta
cd FlowMeta

# 安装开发依赖
pip install -e .

# 运行流水线
python -m flowmeta --input_dir ... --output_dir ...
```

---

## 测试策略

**当前状态：** 项目暂无自动化测试

**测试建议：**
- 单元测试：为 `utils/` 模块添加单元测试
- 集成测试：使用小型测试数据集验证端到端流程
- Mock 测试：模拟外部工具调用（fastp, bowtie2, kraken2）

**测试目录候选：**
- `tests/` - 放置测试文件
- `tests/fixtures/` - 放置测试数据

---

## 编码规范

**代码风格：**
- 遵循 PEP 8 规范
- 函数和类包含详细文档字符串
- 每个模块头部包含作者、邮箱、机构信息

**命名约定：**
- 模块级函数：`run_*` (运行步骤), `check_*` (验证步骤)
- 内部函数：`_*` (私有辅助函数)
- 常量：`UPPER_CASE_WITH_UNDERSCORES`

**日志规范：**
- 使用 `utils/logger.py` 提供的统一日志接口
- 每个步骤有独立的日志文件：`flowmeta-step{N}-{name}-{date}.log`

---

## AI 使用指引

### 项目结构要点

1. **流水线编排：** `flowmeta_base.py` 是核心，定义了 10 步流程的控制逻辑
2. **步骤模块：** 每个步骤独立封装，支持单独运行和重试
3. **辅助脚本：** `helper/` 目录包含数据格式转换和多样性分析工具

### 常见任务

**添加新的流水线步骤：**
1. 在 `flowmeta/steps/` 创建 `stepN_*.py`
2. 实现 `run_*` 和可选的 `check_*` 函数
3. 在 `steps/__init__.py` 中导出新函数
4. 在 `flowmeta_base.py` 中添加步骤控制逻辑

**修改外部工具调用：**
- 工具调用分布在各个 `step*.py` 文件中
- 使用 `subprocess.run()` 执行外部命令
- 注意线程数和批次大小的配置传递

### 关键文件路径

| 文件 | 作用 |
|-----|------|
| `flowmeta/flowmeta_base.py` | 流水线编排主逻辑 |
| `flowmeta/cli.py` | 命令行接口定义 |
| `flowmeta/steps/__init__.py` | 步骤模块导出 |
| `environment.yml` | Conda 环境配置 |

---

## 数据流与输出目录

```
01-raw/           # 用户提供的原始 FASTQ (只读)
02-qc/            # fastp 输出 + 完整性检查
03-hr/            # 去除宿主后的 FASTQ
04-bam/           # Bowtie2 BAM/索引
05-host/          # 可选的宿主序列 (samtools)
06-ku/            # Kraken2 报告/输出
07-bracken/       # Bracken 丰度表
08-ku2/           # 宿主过滤后重运行 (报告 + 多样性指标)
09-mpa/           # 合并矩阵、计数表、最终摘要
```

---

## 外部依赖工具

| 工具 | 用途 | 步骤 |
|-----|------|-----|
| fastp | 质量控制和修剪 | Step 1 |
| bowtie2 | 宿主序列去除 | Step 3 |
| samtools | BAM 处理和宿主序列提取 | Step 5 |
| kraken2 | 物种分类 | Step 7 |
| bracken | 丰度估计 | Step 7, 9 |
| pigz | 并行压缩 | 完整性检查 |
| seqkit | 序列处理工具 | 辅助 |

---

## 许可证

MIT License - Copyright (c) 2025 zdq0808
