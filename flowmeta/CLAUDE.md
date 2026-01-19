[根目录](../CLAUDE.md) > **flowmeta**

---

# flowmeta 模块

## 变更记录 (Changelog)

### 2026-01-19
- 初始化模块文档
- 完成核心功能分析

---

## 模块职责

`flowmeta/` 是 FlowMeta 项目的核心 Python 包，负责宏基因组学分析流水线的端到端编排。该模块将 10 个处理步骤（从 fastp 质控到最终矩阵合并）封装为统一的命令行接口，支持断点续跑、重试机制和共享内存缓存。

**核心功能：**
- 流水线编排与步骤调度
- 命令行接口（CLI）定义
- 错误处理与重试逻辑
- 路径管理和输出目录创建
- 共享内存数据库缓存管理

---

## 入口与启动

### CLI 入口

```bash
# 安装后的命令
flowmeta_base --help

# Python 模块方式
python -m flowmeta --input_dir ... --output_dir ...
```

### 入口文件

| 文件 | 描述 |
|-----|------|
| `__main__.py` | Python 模块入口，调用 `cli.main()` |
| `cli.py` | 命令行接口定义，参数解析和配置构建 |
| `flowmeta_base.py` | 核心流水线编排函数 `flowmeta_base()` |

### 导出的主要函数

```python
from flowmeta import flowmeta_base, FlowMetaError

# 运行完整流水线
paths = flowmeta_base(
    input_dir="/path/to/fastq",
    output_dir="/path/to/output",
    db_bowtie2="/path/to/bowtie2/index",
    db_kraken="/path/to/kraken2/db",
    threads=32,
    batch_size=2
)
```

---

## 对外接口

### CLI 参数（关键）

| 参数 | 必需 | 默认值 | 描述 |
|-----|------|--------|------|
| `--input_dir` | 是 | - | 原始 FASTQ 文件目录 |
| `--output_dir` | 是 | - | 输出目录 |
| `--db_bowtie2` | 是 | - | Bowtie2 宿主索引路径前缀 |
| `--db_kraken` | 是 | - | Kraken2 数据库目录 |
| `--threads` | 否 | 32 | 每个进程的线程数 |
| `--batch` | 否 | 2 | fastp/Kraken 并行处理的样本批次大小 |
| `--step` | 否 | None | 从特定步骤恢复 (1-10) |
| `--step_only` | 否 | False | 只运行指定步骤后停止 |
| `--force` | 否 | False | 忽略 `.task.complete` 标记重新运行 |
| `--skip_integrity_checks` | 否 | False | 跳过完整性检查以加快速度 |
| `--project_prefix` | 否 | "" | 步骤 10 合并输出的项目前缀 |

### Python API

```python
def flowmeta_base(
    input_dir: str,
    output_dir: str,
    db_bowtie2: str,
    db_kraken: str,
    threads: int = 32,
    batch_size: int = 2,
    se: bool = False,
    fastp_length_required: int = 50,
    fastp_retries: int = 3,
    host_retries: int = 3,
    kraken_retries: int = 3,
    enable_bracken_step7: bool = False,
    copy_db_to_shm: bool = True,
    shm_path: str = "/dev/shm/k2ppf",
    min_count: int = 4,
    suffix1: str = "_1.fastq.gz",
    suffix2: str = "_2.fastq.gz",
    skip_host_extract: bool = False,
    skip_integrity_checks: bool = False,
    force: bool = False,
    project_prefix: str = "",
    step: Optional[int] = None,
    step_only: bool = False,
    check_result: bool = False,
) -> Dict[str, str]:
    """运行完整的 10 步流水线或从特定步骤恢复。"""
```

**返回值：** 包含所有输出目录路径的字典

---

## 关键依赖与配置

### Python 依赖

```
numpy>=1.21
pandas>=1.5
```

### 外部工具依赖

| 工具 | 用途 | 在流水线中的步骤 |
|-----|------|----------------|
| fastp | 质量控制和修剪 | Step 1 |
| bowtie2 | 宿主序列去除 | Step 3 |
| samtools | BAM 处理 | Step 5 |
| kraken2 | 物种分类 | Step 7 |
| bracken | 丰度估计 | Step 7, 9 |
| pigz | 并行压缩/完整性检查 | 验证步骤 |
| seqkit | 序列处理 | 辅助 |
| vmtouch (可选) | 共享内存预加载 | Step 6 |

### 配置文件

| 文件 | 用途 |
|-----|------|
| `environment.yml` | Conda 环境配置 |
| `pyproject.toml` | Python 包构建配置 |

---

## 数据模型

### 流水线路径字典

`flowmeta_base()` 返回包含以下键的字典：

```python
{
    "raw": "/path/to/input",          # 原始 FASTQ
    "qc": "/path/to/output/02-qc",    # fastp 输出
    "hr": "/path/to/output/03-hr",    # 去除宿主后 FASTQ
    "bam": "/path/to/output/04-bam",  # Bowtie2 BAM
    "host": "/path/to/output/05-host", # 宿主序列
    "kraken": "/path/to/output/06-ku", # Kraken2 报告
    "bracken": "/path/to/output/07-bracken", # Bracken 输出
    "kraken_filtered": "/path/to/output/08-ku2", # 过滤后 Kraken
    "mpa": "/path/to/output/09-mpa",  # 最终合并矩阵
}
```

### 错误模型

```python
class FlowMetaError(RuntimeError):
    """流水线中不可恢复错误时抛出"""
```

---

## 测试与质量

**当前状态：** 无自动化测试

**关键验证点：**
1. 输入 FASTQ 文件命名约定验证
2. Kraken2 数据库完整性检查 (`hash.k2d`, `opts.k2d`, `taxo.k2d`)
3. 步骤 10 前置条件检查（过滤后的 MPA 和 Bracken 表）

**手动验证建议：**
```bash
# 验证安装
flowmeta_base --help

# 验证配置
flowmeta_base --input_dir ... --output_dir ... --print_config
```

---

## 常见问题 (FAQ)

### Q: 如何从特定步骤恢复？
**A:** 使用 `--step N` 参数。例如 `--step 5` 从步骤 5 开始运行。结合 `--step_only` 只运行该步骤。

### Q: 如何强制重新运行某个步骤？
**A:** 使用 `--force` 参数忽略 `.task.complete` 标记。

### Q: 共享内存缓存有什么作用？
**A:** 将 Kraken2 数据库复制到 `/dev/shm` 可显著加速分类步骤。使用 `--no_shm` 禁用。

### Q: 如何处理单端测序数据？
**A:** 使用 `--se` 标志，流水线将期望单端 FASTQ 文件。

### Q: 如何跳过完整性检查以加快速度？
**A:** 使用 `--skip_integrity_checks`。这会跳过 pigz 验证步骤。

---

## 相关文件清单

### 核心文件

```
flowmeta/
├── __init__.py           # 包导出定义
├── __main__.py           # Python 模块入口
├── cli.py                # CLI 实现
├── flowmeta_base.py      # 流水线编排核心
├── steps/                # 步骤模块子目录
├── utils/                # 工具函数子目录
└── helper/               # 辅助脚本子目录
```

### 子模块详情

- **`steps/`**: 包含 step1_qc.py 到 step6_merge_results.py
- **`utils/`**: logger.py, check_files.py
- **`helper/`**: 数据处理和分析辅助脚本

---

## 架构设计要点

### 步骤编排模式

流水线采用顺序执行模式，每个步骤：
1. 检查是否应该运行（基于 `--step` 和 `--step_only`）
2. 检查 `.task.complete` 标记（除非 `--force`）
3. 执行主要逻辑
4. 可选：验证输出
5. 失败时重试（配置的重试次数）

### 重试机制

支持重试的步骤：
- Step 1 (fastp): `--fastp_retries`
- Step 3 (Bowtie2): `--host_retries`
- Step 7 (Kraken/Bracken): `--kraken_retries`

### 检查点系统

每个步骤完成后写入 `*.task.complete` 文件：
- 文件名格式: `{sample_id}.task.complete`
- 位置: 各步骤输出目录
- 用途: 断点续跑、避免重复计算

---

## 调用示例

### 完整流水线运行

```bash
flowmeta_base \
    --input_dir /data/raw_fastq \
    --output_dir /data/flowmeta_results \
    --db_bowtie2 /db/human/bowtie2_index \
    --db_kraken /db/kraken2/standard \
    --threads 16 \
    --batch 4
```

### 从步骤 7 恢复

```bash
flowmeta_base \
    --input_dir /data/raw_fastq \
    --output_dir /data/flowmeta_results \
    --db_bowtie2 /db/human/bowtie2_index \
    --db_kraken /db/kraken2/standard \
    --step 7
```

### 仅运行步骤 10（合并结果）

```bash
flowmeta_base \
    --input_dir /data/raw_fastq \
    --output_dir /data/flowmeta_results \
    --db_bowtie2 /db/human/bowtie2_index \
    --db_kraken /db/kraken2/standard \
    --step 10 \
    --step_only \
    --project_prefix SMOOTH-
```

### 跳过完整性检查（快速模式）

```bash
flowmeta_base \
    --input_dir /data/raw_fastq \
    --output_dir /data/flowmeta_results \
    --db_bowtie2 /db/human/bowtie2_index \
    --db_kraken /db/kraken2/standard \
    --skip_integrity_checks
```
