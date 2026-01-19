[根目录](../../CLAUDE.md) > [flowmeta](../CLAUDE.md) > **steps**

---

# steps 模块

## 变更记录 (Changelog)

### 2026-01-19
- 初始化模块文档
- 完成 6 个步骤模块分析

---

## 模块职责

`steps/` 模块包含 FlowMeta 流水线的所有处理步骤实现。每个步骤封装为独立的 Python 模块，负责执行特定的生物信息学分析任务（如质控、宿主去除、物种分类等），并支持完整性检查和重试机制。

**核心功能：**
- 实现流水线的 10 个逻辑步骤
- 每个步骤独立可测试和可维护
- 支持任务完成标记 (`.task.complete`)
- 独立的日志文件记录
- 并行处理支持（多进程/多线程）

---

## 入口与启动

### 模块导出

```python
from flowmeta.steps import (
    run_fastp_qc,              # Step 1: fastp 质控
    check_fastp_results,       # Step 2: fastp 结果验证
    run_remove_host,           # Step 3: Bowtie2 宿主去除
    check_host_remove_results, # Step 4: 宿主去除验证
    run_extract_host,          # Step 5: samtools 宿主序列提取
    run_kraken_bracken,        # Step 7: Kraken2/Bracken 分类
    check_kraken_results,      # Step 8: Kraken 结果验证
    run_remove_host_counts,    # Step 9: 宿主分类过滤
    run_merge_step,            # Step 10: 合并结果矩阵
)
```

**注意：** `run_merge_step` 需要 pandas/numpy 依赖，如果缺失则导入失败（设置 `STEP6_IMPORT_ERROR`）

---

## 对外接口

### Step 1 & 2: 质量控制 (step1_qc.py)

```python
def run_fastp_qc(
    input_dir: str,
    output_dir: str,
    num_threads: int = 32,
    suffix1: str = "_1.fastq.gz",
    batch_size: int = 2,
    se: bool = False,
    length_required: int = 50,
    skip_integrity_checks: bool = False,
    force: bool = False,
) -> None:
    """使用 fastp 进行 FASTQ 质量控制和修剪。"""

def check_fastp_results(
    output_dir: str,
    suffix1: str = "_1.fastq.gz",
) -> Tuple[int, int]:
    """验证 fastp 输出文件的完整性。返回 (有效样本数, 无效样本数)"""
```

### Step 3 & 4: 宿主去除 (step2_remove_host.py)

```python
def run_remove_host(
    input_dir: str,
    output_dir: str,
    bam_dir: str,
    db_bowtie2: str,
    threads: int = 32,
    suffix1: str = "_1.fastq.gz",
    suffix2: str = "_2.fastq.gz",
    skip_integrity_checks: bool = False,
    force: bool = False,
) -> None:
    """使用 Bowtie2 去除宿主序列。"""

def check_host_remove_results(
    output_dir: str,
) -> Tuple[int, int]:
    """验证宿主去除后的 FASTQ 文件。"""
```

### Step 5: 宿主序列提取 (step3_extract_host.py)

```python
def run_extract_host(
    bam_dir: str,
    output_dir: str,
    mode: str = "mapped_anypair",
    samtools_threads: int = 32,
    pigz_threads: int = 32,
    force: bool = False,
) -> None:
    """从 BAM 文件中提取宿主序列（用于 HLA/mtDNA 分析）。"""
```

### Step 7 & 8: 物种分类 (step4_kraken_bracken.py)

```python
def run_kraken_bracken(
    input_dir: str,
    kraken_dir: str,
    bracken_dir: str,
    db_kraken: str,
    helper_path: str,
    batch_size: int = 2,
    num_threads: int = 32,
    se: bool = False,
    force: bool = False,
    run_bracken: bool = False,
) -> None:
    """使用 Kraken2 进行物种分类，可选运行 Bracken。"""

def check_kraken_results(
    kraken_dir: str,
) -> Tuple[int, int]:
    """验证 Kraken2 报告文件的完整性。"""
```

### Step 9: 宿主分类过滤 (step5_remove_host_counts.py)

```python
def run_remove_host_counts(
    kraken_dir: str,
    output_dir: str,
    db_kraken: str,
    helper_path: str,
    batch_size: int = 2,
    min_count: int = 4,
    force: bool = False,
) -> None:
    """从 Kraken 报告中移除宿主分类，重新运行 Bracken。"""
```

### Step 10: 结果合并 (step6_merge_results.py)

```python
def run_merge_step(
    work_dir: str,
    input_dir: str,
    output_dir: str,
    helper_path: str,
    mpa_suffix: str = ".nohuman.kraken.mpa.std.txt",
    report_suffix: str = ".nohuman.kraken.report.std.txt",
    force: bool = False,
    prefix: str = "",
) -> None:
    """合并 Kraken/Bracken 输出为 OTU/MPA 矩阵。"""
```

---

## 关键依赖与配置

### 外部工具

| 步骤 | 工具 | 用途 |
|-----|------|------|
| 1 | fastp | 质量控制和修剪 |
| 2 | pigz | 完整性检查（压缩测试） |
| 3 | bowtie2 | 宿主比对 |
| 3 | samtools | BAM 格式转换 |
| 5 | samtools | 宿主序列提取 |
| 5 | pigz | 并行压缩 |
| 7 | kraken2 | 物种分类 |
| 7 | bracken | 丰度估计（可选） |
| 9 | kraken2, bracken | 重新分类 |
| 10 | Python (pandas) | 数据合并 |

### Python 依赖

```
# Step 10 需要
pandas >= 1.5
numpy >= 1.21

# Step 9 可选
scipy (用于 Fisher's alpha)
```

---

## 数据模型

### 任务完成标记

每个步骤完成后生成 `{sample_id}.task.complete` 文件：
```python
# 示例文件路径
02-qc/SAMPLE001.task.complete
03-hr/SAMPLE001.task.complete
06-ku/SAMPLE001.kraken.task.complete
```

### 输出文件命名约定

| 步骤 | 输出文件模式 |
|-----|-------------|
| 1 (fastp) | `{sample}_fastp.json`, `{sample}_fastp.html` |
| 2 (验证) | `{sample}.task.complete` |
| 3 (Bowtie2) | `{sample}_host_remove_R1.fastq.gz`, `{sample}.bam` |
| 5 (samtools) | `{sample}_host_R1.fastq.gz` |
| 7 (Kraken2) | `{sample}.kraken.report.std.txt`, `{sample}.kraken.output.std.txt` |
| 7 (Bracken) | `{sample}.{level}.bracken` |
| 9 (过滤) | `{sample}.nohuman.kraken.mpa.std.txt`, `{sample}.nohuman.bracken` |

---

## 测试与质量

**当前状态：** 无自动化测试

**验证策略：**
- `check_*` 函数验证关键步骤的输出
- 使用 pigz 测试 FASTQ 文件完整性
- 检查必需的输出文件是否存在且非空

**测试建议：**
1. 使用小型测试数据集验证每个步骤
2. Mock 外部工具调用进行单元测试
3. 集成测试验证端到端流程

---

## 常见问题 (FAQ)

### Q: 如何只运行特定步骤？
**A:** 使用主流程的 `--step N` 和 `--step_only` 参数，而不是直接调用步骤函数。

### Q: 步骤 7 默认不运行 Bracken？
**A:** 是的，默认 `run_bracken=False`。使用 CLI 的 `--enable_bracken_step7` 启用。

### Q: 为什么 Step 10 可能不可用？
**A:** Step 10 需要 pandas 和 numpy。如果导入失败，`run_merge_step` 为 `None`。

### Q: 如何增加并行处理的样本数？
**A:** 调整 `batch_size` 参数（默认 2），控制同时处理的样本数量。

### Q: 完整性检查会影响性能吗？
**A:** 是的，使用 pigz 测试每个 FASTQ 文件。使用 `--skip_integrity_checks` 跳过。

---

## 相关文件清单

```
flowmeta/steps/
├── __init__.py              # 模块导出
├── step1_qc.py              # fastp 质控 + 验证
├── step2_remove_host.py     # Bowtie2 宿主去除 + 验证
├── step3_extract_host.py    # samtools 宿主序列提取
├── step4_kraken_bracken.py  # Kraken2/Bracken 分类 + 验证
├── step5_remove_host_counts.py  # 宿主分类过滤 + 重新分类
└── step6_merge_results.py   # 结果矩阵合并
```

### 文件行数概览

| 文件 | 大约行数 | 主要功能 |
|-----|---------|---------|
| step1_qc.py | ~500+ | fastp 调用、完整性检查、并行处理 |
| step2_remove_host.py | ~400+ | Bowtie2 调用、SAM 处理 |
| step3_extract_host.py | ~200+ | samtools fastq 提取 |
| step4_kraken_bracken.py | ~500+ | Kraken2/Bracken 调用、报告验证 |
| step5_remove_host_counts.py | ~600+ | 宿主分类过滤、多样性计算 |
| step6_merge_results.py | ~400+ | 矩阵合并、辅助脚本调用 |

---

## 步骤详情

### Step 1: fastp 质量控制

**输入：** 原始 FASTQ 文件（`_1.fastq.gz`, `_2.fastq.gz`）
**输出：** 修剪后的 FASTQ、JSON/HTML 报告
**工具：** fastp
**关键参数：**
- `--length_required`: 最小读长（默认 50）
- `--thread`: 线程数
- `--json` / `--html`: 报告输出

**验证方法：** pigz 压缩测试

### Step 3: Bowtie2 宿主去除

**输入：** fastp 处理后的 FASTQ
**输出：** 去除宿主后的 FASTQ、BAM 文件
**工具：** bowtie2, samtools
**关键参数：**
- `--very-sensitive`: 比对敏感度
- `--threads`: 线程数
- `--un-conc`: 输出未比对序列

**验证方法：** 检查输出 FASTQ 文件完整性

### Step 5: 宿主序列提取

**输入：** BAM 文件
**输出：** 宿主序列 FASTQ（用于 HLA/mtDNA 分析）
**工具：** samtools fastq
**模式：**
- `mapped_anypair`: 提取任一端比对的序列
- 其他模式支持不同提取策略

### Step 7: Kraken2/Bracken 分类

**输入：** 去除宿主后的 FASTQ
**输出：** Kraken2 报告、可选 Bracken 表
**工具：** kraken2, bracken
**关键参数：**
- `--db`: 数据库路径
- `--threads`: 线程数
- `--report`: 输出格式化报告

**验证方法：** 检查报告文件格式和内容

### Step 9: 宿主分类过滤

**输入：** Kraken2 报告
**输出：** 过滤后的报告、重新运行的 Bracken
**处理：**
1. 移除人类/宿主相关的 taxid
2. 重新运行 Bracken 估计丰度
3. 计算多样性指标（可选）

### Step 10: 结果合并

**输入：** 所有样本的过滤后报告
**输出：** OTU 矩阵、MPA 矩阵、合并的 Bracken 表
**工具：** helper/ 目录中的辅助脚本
**输出前缀：** 可配置项目前缀（如 `SMOOTH-`）

---

## 并行处理策略

### 批处理模式

```python
# 使用多进程池处理样本批次
with Pool(processes=batch_size) as pool:
    results = pool.map(process_sample, sample_list)
```

### 线程配置

- **外部工具线程：** 通过 `--threads` 参数传递给 fastp/bowtie2/kraken2
- **批处理大小：** `--batch` 控制并行样本数
- **压缩线程：** pigz 使用独立线程池

---

## 日志记录

每个步骤生成独立的日志文件：
```
flowmeta-step1-fastp-20260119.log
flowmeta-step2-bowtie2-20260119.log
flowmeta-step4-kraken-20260119.log
...
```

日志内容包括：
- 时间戳
- 执行的命令
- 成功/失败状态
- 错误信息

---

## 错误处理

### 重试机制

支持重试的步骤在失败时会：
1. 删除部分生成的输出文件
2. 重新执行步骤
3. 达到最大重试次数后抛出 `FlowMetaError`

### 错误传播

```python
from ..utils import log_error
from ..flowmeta_base import FlowMetaError

# 致命错误
raise FlowMetaError("Kraken2 database incomplete")

# 警告继续
log_warning("vmtouch preload failed; continuing without preload")
```
