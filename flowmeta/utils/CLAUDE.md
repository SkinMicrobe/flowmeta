[根目录](../../CLAUDE.md) > [flowmeta](../CLAUDE.md) > **utils**

---

# utils 模块

## 变更记录 (Changelog)

### 2026-01-19
- 初始化模块文档
- 完成工具函数分析

---

## 模块职责

`utils/` 模块提供 FlowMeta 流水线使用的通用工具函数，包括日志记录、文件完整性检查、配对文件验证等。这些工具函数被流水线的各个步骤模块共享使用。

**核心功能：**
- 统一的日志记录接口（彩色控制台输出）
- FASTQ 文件完整性检查（使用 pigz）
- 配对文件验证和清理
- 文件删除工具

---

## 入口与启动

### 模块导出

```python
from flowmeta.utils import (
    # 日志函数
    print_colorful_message,
    log_info,
    log_warning,
    log_error,
    log_success,
    # 文件检查函数
    check_fastq_integrity,
    check_paired_files,
    delete_sample_files,
)
```

---

## 对外接口

### 日志函数

```python
def print_colorful_message(message: str, color: str) -> None:
    """
    打印彩色消息到控制台。

    Args:
        message: 要打印的消息
        color: 颜色代码 ('red', 'green', 'yellow', 'blue', 'magenta', 'cyan', 'white')
    """

def log_info(message: str) -> None:
    """打印带时间戳的 INFO 级别消息。"""

def log_warning(message: str) -> None:
    """打印黄色 WARNING 消息。"""

def log_error(message: str) -> None:
    """打印红色 ERROR 消息。"""

def log_success(message: str) -> None:
    """打印绿色 SUCCESS 消息。"""
```

### 文件检查函数

```python
def check_fastq_integrity(fastq_file: str, threads: int = 16) -> bool:
    """
    使用 pigz 检查 FASTQ 文件是否损坏。

    Args:
        fastq_file: FASTQ 文件路径
        threads: pigz 线程数

    Returns:
        True 如果文件完整，False 否则
    """

def check_paired_files(
    sample_id: str,
    directory: str,
    suffix1: str = "_1.fastq.gz",
    suffix2: str = "_2.fastq.gz",
    threads: int = 16
) -> Tuple[bool, List[str]]:
    """
    检查配对的 FASTQ 文件是否有效。

    Args:
        sample_id: 样本 ID
        directory: 包含文件的目录
        suffix1: R1 文件后缀
        suffix2: R2 文件后缀
        threads: 检查时的线程数

    Returns:
        (all_valid, invalid_files) - (是否全部有效, 无效文件列表)
    """

def delete_sample_files(
    sample_id: str,
    directory: str,
    patterns: List[str]
) -> List[str]:
    """
    删除匹配模式的所有样本文件。

    Args:
        sample_id: 样本 ID
        directory: 包含文件的目录
        patterns: 要删除的文件模式列表

    Returns:
        已删除文件路径列表
    """
```

---

## 关键依赖与配置

### 外部工具

| 工具 | 用途 | 必需 |
|-----|------|-----|
| pigz | FASTQ 完整性检查 | 否（缺失时跳过检查） |

### Python 依赖

```
# 无额外依赖
# 仅使用标准库
```

---

## 数据模型

### 日志格式

```
[2026-01-19 09:55:27] [INFO] Starting pipeline
[2026-01-19 09:55:28] [WARNING] File integrity check skipped
[2026-01-19 09:55:29] [ERROR] Failed to process sample
[2026-01-19 09:55:30] [SUCCESS] Pipeline completed
```

### 配对文件路径

```python
# 示例
sample_id = "SAMPLE001"
directory = "/data/02-qc"
suffix1 = "_1.fastq.gz"
suffix2 = "_2.fastq.gz"

# 生成的路径
r1_file = "/data/02-qc/SAMPLE001_1.fastq.gz"
r2_file = "/data/02-qc/SAMPLE001_2.fastq.gz"
```

---

## 测试与质量

**当前状态：** 无自动化测试

**测试建议：**

### 单元测试示例

```python
# tests/test_utils.py
import pytest
from flowmeta.utils import check_paired_files, delete_sample_files

def test_check_paired_files():
    """测试配对文件检查"""
    valid, invalid = check_paired_files(
        sample_id="TEST001",
        directory="tests/fixtures/qc",
        suffix1="_1.fastq.gz",
        suffix2="_2.fastq.gz"
    )
    assert valid is True
    assert len(invalid) == 0

def test_delete_sample_files():
    """测试文件删除"""
    deleted = delete_sample_files(
        sample_id="TEST001",
        directory="/tmp/test",
        patterns=["_1.fastq.gz", "_2.fastq.gz"]
    )
    assert len(deleted) == 2
```

---

## 常见问题 (FAQ)

### Q: pigz 不可用会发生什么？
**A:** `check_fastq_integrity` 会返回 `False` 并记录警告。流水线可能跳过完整性检查或认为文件无效。

### Q: 如何禁用完整性检查？
**A:** 使用 CLI 参数 `--skip_integrity_checks`，这将跳过所有调用 `check_*_integrity` 的地方。

### Q: 日志可以同时输出到文件和控制台吗？
**A:** 是的。各个步骤模块在调用 `utils` 日志函数的同时，也会写入步骤特定的日志文件。

### Q: 支持哪些颜色？
**A:** red, green, yellow, blue, magenta, cyan, white。使用 ANSI 转义码实现。

---

## 相关文件清单

```
flowmeta/utils/
├── __init__.py       # 模块导出定义
├── logger.py         # 日志函数实现
└── check_files.py    # 文件检查函数实现
```

### 文件详情

#### logger.py

```python
# 主要函数
- print_colorful_message()  # 彩色输出
- log_info()                # 信息日志
- log_warning()             # 警告日志（黄色）
- log_error()               # 错误日志（红色）
- log_success()             # 成功日志（绿色）
```

**特点：**
- 所有日志包含 ISO 8601 时间戳
- 使用 ANSI 颜色代码（Unix/Linux 兼容）
- 简单无依赖的设计

#### check_files.py

```python
# 主要函数
- check_fastq_integrity()    # 单文件完整性检查
- check_paired_files()       # 配对文件检查
- delete_sample_files()      # 批量文件删除
```

**特点：**
- 使用 `subprocess.run()` 调用 pigz
- 优雅处理 `FileNotFoundError`（pigz 未安装）
- 返回详细的无效文件列表用于调试

---

## 使用示例

### 基本日志记录

```python
from flowmeta.utils import log_info, log_success, log_error

log_info("Starting processing")
log_success("Processing completed")
log_error("An error occurred")
```

### 文件完整性检查

```python
from flowmeta.utils import check_fastq_integrity

if check_fastq_integrity("/data/sample_1.fastq.gz", threads=16):
    print("File is valid")
else:
    print("File is corrupted or missing")
```

### 配对文件验证

```python
from flowmeta.utils import check_paired_files

valid, invalid = check_paired_files(
    sample_id="SAMPLE001",
    directory="/data/02-qc",
    suffix1="_1.fastq.gz",
    suffix2="_2.fastq.gz"
)

if valid:
    print("Both R1 and R2 are valid")
else:
    print(f"Invalid files: {invalid}")
```

### 清理失败的样本

```python
from flowmeta.utils import delete_sample_files

# 删除处理失败的所有相关文件
deleted = delete_sample_files(
    sample_id="SAMPLE001",
    directory="/data/02-qc",
    patterns=[
        "_1.fastq.gz",
        "_2.fastq.gz",
        "_fastp.json",
        "_fastp.html"
    ]
)
print(f"Deleted {len(deleted)} files")
```

---

## 实现细节

### pigz 完整性检查

```python
def check_fastq_integrity(fastq_file, threads=16):
    # 1. 检查文件存在
    if not os.path.exists(fastq_file):
        return False

    # 2. 检查文件非空
    if os.path.getsize(fastq_file) == 0:
        return False

    # 3. 使用 pigz -t 测试压缩文件
    try:
        subprocess.run(
            ["pigz", "-t", "-p", str(threads), fastq_file],
            check=True,
            capture_output=True
        )
        return True
    except subprocess.CalledProcessError:
        return False
    except FileNotFoundError:
        # pigz 未安装
        return False
```

### 彩色输出实现

```python
def print_colorful_message(message, color):
    colors = {
        'red': '\033[91m',
        'green': '\033[92m',
        'yellow': '\033[93m',
        'blue': '\033[94m',
        'magenta': '\033[95m',
        'cyan': '\033[96m',
        'white': '\033[97m',
    }
    end_color = '\033[0m'
    colored = f"{colors[color]}{message}{end_color}"
    print(colored)
```

---

## 扩展建议

### 添加新的日志级别

如果需要更多日志级别（如 DEBUG），可以在 `logger.py` 中添加：

```python
def log_debug(message: str) -> None:
    """Print debug message in blue"""
    timestamp = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    print_colorful_message(f"[{timestamp}] [DEBUG] {message}", "blue")
```

### 添加其他文件检查

```python
def check_bam_integrity(bam_file: str) -> bool:
    """使用 samtools quickcheck 检查 BAM 文件"""
    try:
        subprocess.run(
            ["samtools", "quickcheck", bam_file],
            check=True,
            capture_output=True
        )
        return True
    except subprocess.CalledProcessError:
        return False
```

---

## 性能考虑

### pigz 线程数

- 默认使用 16 线程
- 可通过参数调整
- 过高线程数可能导致 I/O 瓶颈

### 文件检查开销

- 每个文件需要完整解压验证
- 对于大文件（>1GB）可能需要数秒
- 使用 `--skip_integrity_checks` 跳过以加速

---

## 安全注意事项

### 文件删除

`delete_sample_files()` 会永久删除文件，使用时注意：
1. 确认目录路径正确
2. 确认模式匹配预期文件
3. 考虑先移动到临时目录而非直接删除

### 外部命令执行

- `subprocess.run()` 使用 `check=True` 确保命令失败时抛出异常
- 使用 `capture_output=True` 避免敏感信息泄露到标准输出
