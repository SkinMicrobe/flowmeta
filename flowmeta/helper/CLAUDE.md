[根目录](../../CLAUDE.md) > [flowmeta](../CLAUDE.md) > **helper**

---

# helper 模块

## 变更记录 (Changelog)

### 2026-01-19
- 初始化模块文档
- 完成 12 个辅助脚本分析

---

## 模块职责

`helper/` 模块包含一系列数据处理和分析辅助脚本，主要用于 Kraken2/Bracken 输出结果的后处理、格式转换和多样性分析。这些脚本源自 itm_helper 项目，为流水线提供数据转换和分析能力。

**核心功能：**
- Kraken2 报告格式转换（kreport -> mpa, kreport -> krona）
- Bracken 输出合并和处理
- OTU 表生成
- Alpha/Beta 多样性计算
- 分类学数据处理

---

## 入口与启动

### 模块导出

```python
# helper 模块主要是独立脚本，通常作为子进程调用
import subprocess
subprocess.run(["python", "/path/to/helper/combine_mpa.py", args...])
```

### 主要脚本列表

| 脚本 | 功能 | 输入 | 输出 |
|-----|------|------|------|
| `alpha_diversity.py` | Alpha 多样性计算 | Bracken 文件 | 多样性指数 |
| `beta_diversity.py` | Beta 多样性计算 | 多样本 Bracken | 距离矩阵 |
| `combine_bracken_outputs.py` | 合并 Bracken 输出 | 多个 Bracken 表 | 合并表 |
| `combine_bracken_outputs2.py` | Bracken 合并（版本2） | 多个 Bracken 表 | 合并表 |
| `combine_kreports.py` | 合并 Kraken 报告 | 多个 kreport | 合并报告 |
| `combine_mpa.py` | 合并 MPA 格式 | 多个 MPA 文件 | 合并 MPA |
| `extract_kraken_reads.py` | 提取 Kraken 读段 | Kraken 输出 | 筛选序列 |
| `kraken2otu.py` | Kraken 转 OTU 表 | Kraken 报告 | OTU 表 |
| `kreport2krona.py` | Kreport 转 Krona | Kraken 报告 | Krona 格式 |
| `kreport2mpa.py` | Kreport 转 MPA | Kraken 报告 | MPA 格式 |
| `make_kreport.py` | 生成 Kraken 报告 | Kraken 输出 | Kreport |
| `make_ktaxonomy.py` | 生成分类学文件 | - | 分类学数据 |
| `multipleFieldSelection.py` | 多字段选择工具 | 表格 | 筛选表格 |

---

## 对外接口

### Alpha 多样性 (alpha_diversity.py)

```bash
python alpha_diversity.py \
    -f bracken_output.txt \
    -a Sh  # Sh, BP, Si, ISi, F
```

**支持的多样性指数：**
- `Sh`: Shannon's diversity
- `BP`: Berger-Parker's dominance
- `Si`: Simpson's index
- `ISi`: Inverse Simpson's index
- `F`: Fisher's alpha (需要 scipy)

### Beta 多样性 (beta_diversity.py)

```bash
python beta_diversity.py \
    --input_dir ./bracken_outputs \
    --level S  # 分类级别
```

### Bracken 合并 (combine_bracken_outputs.py)

```bash
python combine_bracken_outputs.py \
    --input_dir ./bracken_results \
    --level S \
    --output combined_bracken_S.tsv
```

### Kraken 转 MPA (kreport2mpa.py)

```bash
python kreport2mpa.py \
    -i sample.kraken.report.txt \
    -o sample.mpa.txt
```

### Kraken 转 OTU (kraken2otu.py)

```bash
python kraken2otu.py \
    -i sample.kraken.report.txt \
    -o sample.otu.tsv
```

### Kreport 转 Krona (kreport2krona.py)

```bash
python kreport2krona.py \
    -i sample.kraken.report.txt \
    -o sample.krona.txt
```

### 合并 MPA (combine_mpa.py)

```bash
python combine_mpa.py \
    --input_dir ./mpa_files \
    --output combined.mpa.txt
```

---

## 关键依赖与配置

### Python 依赖

```
# 基础依赖
numpy >= 1.21
pandas >= 1.5

# 可选依赖（Fisher's alpha）
scipy

# 命令行参数
argparse (标准库)
```

### 外部工具

| 工具 | 用途 | 脚本 |
|-----|------|-----|
| krona | 可视化 | kreport2krona.py |
| 无 | - | 大多数脚本独立运行 |

---

## 数据模型

### Bracken 输出格式

```
name   taxonomy_id  taxonomy_lvl  ...  est_reads
E.coli    562          S          ...    1000
```

### Kraken Kreport 格式

```
percentage   reads   taxid   rank   name
15.5   15000   562     S      Escherichia coli
```

### MPA 格式

```
k__Bacteria;p__Proteobacteria;...   1000   50
```

### OTU 表格式

```
OTU_ID   Sample1   Sample2   Sample3
E.coli   1000      500       750
```

---

## 测试与质量

**当前状态：** 无自动化测试

**测试建议：**

### 单元测试示例

```python
# tests/test_helper.py
import pytest
import subprocess

def test_kreport2mpa():
    """测试 Kraken 报告转 MPA"""
    result = subprocess.run([
        "python", "helper/kreport2mpa.py",
        "-i", "tests/fixtures/sample.kraken.report.txt",
        "-o", "/tmp/test.mpa"
    ], capture_output=True)
    assert result.returncode == 0
    assert os.path.exists("/tmp/test.mpa")

def test_alpha_diversity():
    """测试 Alpha 多样性计算"""
    result = subprocess.run([
        "python", "helper/alpha_diversity.py",
        "-f", "tests/fixtures/bracken.txt",
        "-a", "Sh"
    ], capture_output=True, text=True)
    assert "Shannon's diversity" in result.stdout
```

---

## 常见问题 (FAQ)

### Q: alpha_diversity.py 支持哪些多样性指数？
**A:** Shannon (Sh), Berger-Parker (BP), Simpson (Si), Inverse Simpson (ISi), Fisher's alpha (F，需要 scipy)

### Q: combine_bracken_outputs.py 和 combine_bracken_outputs2.py 有什么区别？
**A:** 两者功能类似但实现不同，可能针对不同的输出格式或合并策略。建议查看源码确认具体差异。

### Q: 如何将 Kraken 输出转换为 Krona 可视化？
**A:** 使用 `kreport2krona.py` 生成 Krona 格式文件，然后用 `ktImportTaxonomy` 导入。

### Q: Fisher's alpha 计算失败怎么办？
**A:** Fisher's alpha 需要 scipy。如果未安装，使用 pip 安装：`pip install scipy`

### Q: 如何选择分类级别（level）？
**A:** 常见级别：
- `D`: 域 (Domain)
- `K`: 界 (Kingdom)
- `P`: 门 (Phylum)
- `C`: 纲 (Class)
- `O`: 目 (Order)
- `F`: 科 (Family)
- `G`: 属 (Genus)
- `S`: 种 (Species)

---

## 相关文件清单

```
flowmeta/helper/
├── __init__.py                  # 模块定义
├── alpha_diversity.py           # Alpha 多样性
├── beta_diversity.py            # Beta 多样性
├── combine_bracken_outputs.py   # Bracken 合并
├── combine_bracken_outputs2.py  # Bracken 合并 v2
├── combine_kreports.py          # Kraken 报告合并
├── combine_mpa.py               # MPA 合并
├── conta_list.txt               # 污染物列表
├── extract_kraken_reads.py      # 提取 Kraken 读段
├── kraken2otu.py                # Kraken 转 OTU
├── kreport2krona.py             # Kreport 转 Krona
├── kreport2mpa.py               # Kreport 转 MPA
├── make_kreport.py              # 生成 Kraken 报告
├── make_ktaxonomy.py            # 生成分类学文件
└── multipleFieldSelection.py    # 多字段选择
```

### 文件大小概览

| 文件 | 大约行数 | 主要功能 |
|-----|---------|---------|
| alpha_diversity.py | ~100 | 5 种 alpha 多样性指数计算 |
| beta_diversity.py | ~150 | 样本间 beta 多样性 |
| combine_bracken_outputs.py | ~200 | Bracken 表合并 |
| combine_bracken_outputs2.py | ~200 | Bracken 合并替代方案 |
| combine_kreports.py | ~150 | Kraken 报告合并 |
| combine_mpa.py | ~100 | MPA 格式合并 |
| kreport2mpa.py | ~150 | 格式转换 |
| kraken2otu.py | ~200 | OTU 表生成 |
| kreport2krona.py | ~100 | Krona 兼容格式 |

---

## 使用示例

### Alpha 多样性计算

```bash
# 计算 Shannon 多样性
python helper/alpha_diversity.py \
    -f sample.bracken \
    -a Sh

# 计算 Berger-Parker 指数
python helper/alpha_diversity.py \
    -f sample.bracken \
    -a BP

# 计算 Fisher's alpha (需要 scipy)
python helper/alpha_diversity.py \
    -f sample.bracken \
    -a F
```

### 合并多样本的 Bracken 输出

```bash
# 合并属级别
python helper/combine_bracken_outputs.py \
    --input_dir ./results/07-bracken \
    --level G \
    --output combined_genus.tsv

# 合并种级别
python helper/combine_bracken_outputs.py \
    --input_dir ./results/07-bracken \
    --level S \
    --output combined_species.tsv
```

### Kraken 报告转 MPA

```bash
# 单个样本
python helper/kreport2mpa.py \
    -i sample.kraken.report.txt \
    -o sample.mpa.txt

# 批量转换
for file in *.kraken.report.txt; do
    python helper/kreport2mpa.py \
        -i "$file" \
        -o "${file%.txt}.mpa.txt"
done
```

### 生成 Krona 可视化输入

```bash
# 转换为 Krona 格式
python helper/kreport2krona.py \
    -i sample.kraken.report.txt \
    -o sample.krona.txt

# 使用 Krona 工具可视化
ktImportTaxonomy sample.krona.txt -o sample.krona.html
```

### 合并 MPA 文件

```bash
# 合并所有样本的 MPA
python helper/combine_mpa.py \
    --input_dir ./results/08-ku2 \
    --output combined_all_samples.mpa.txt
```

---

## 实现细节

### Shannon 多样性计算

```python
def shannons_alpha(p):
    # H = -sum(pi * ln(pi))
    h = [i * math.log(i) for i in p]
    return -1 * sum(h)
```

### Berger-Parker 指数

```python
def berger_parkers_alpha(p):
    # d = Nmax / N = max(p)
    return max(p)
```

### Simpson 指数

```python
def simpsons_alpha(D):
    # 1 - D
    # D = sum(ni*(ni-1)) / (N*(N-1))
    return 1 - D
```

---

## 在流水线中的使用

这些辅助脚本主要在以下流水线步骤中被调用：

1. **Step 9 (run_remove_host_counts):** 计算多样性指标
2. **Step 10 (run_merge_step):** 合并结果矩阵
   - `combine_bracken_outputs.py`
   - `combine_mpa.py`
   - `kreport2mpa.py`
   - `kraken2otu.py`

---

## 性能优化建议

### 大批量处理

```bash
# 使用 GNU parallel 并行处理
ls *.kraken.report.txt | parallel -j 4 \
    'python helper/kreport2mpa.py -i {} -o {.}.mpa.txt'
```

### 内存优化

- 对于非常大的 Bracken 表，考虑分块处理
- 使用 pandas 的 `chunksize` 参数读取大文件
- 合并时使用生成器而非一次性加载所有文件

---

## 输出质量检查

### 验证 MPA 格式

```bash
# 检查 MPA 文件格式
head -n 5 combined.mpa.txt
# 应该看到分类学路径和计数值
```

### 验证多样性指数

```bash
# Shannon 指数通常在 1.5 - 4.0 之间
# Berger-Parker 在 0 - 1 之间
python helper/alpha_diversity.py -f sample.bracken -a Sh
```

---

## 与下游工具的集成

### MetaPhlAn 兼容性

MPA 格式与 MetaPhlAn3 输出兼容，可用于：
- 跨平台分析
- 与其他宏基因组工具比较
- 标准化可视化

### QIIME2 兼容性

OTU 表格式可转换为 QIIME2 格式：
```bash
# 转换为 BIOM 格式
biom convert -i otu_table.tsv -o otu_table.biom \
    --to-json --table-type "OTU table"
```

---

## 故障排除

### ImportError: No module named 'scipy'

```bash
# 安装 scipy
pip install scipy
# 或
conda install scipy
```

### 内存不足

```python
# 减少并行批次大小
# 在流水线中使用 --batch 1
```

### 空输出文件

检查输入文件是否包含数据：
```bash
wc -l input.bracken
head -n 5 input.bracken
```

---

## 扩展建议

### 添加新的多样性指数

在 `alpha_diversity.py` 中添加：

```python
def chao1_alpha(S, f1, f2):
    """Chao1 估算量"""
    return S + (f1**2) / (2*f2) if f2 > 0 else S
```

### 添加新的格式转换

创建新脚本 `kreport2biom.py`：

```python
#!/usr/bin/env python
# 将 Kraken 报告转换为 BIOM 格式
import biom
import sys

# 实现转换逻辑
```
