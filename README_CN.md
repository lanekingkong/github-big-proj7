# GeneSight AI — 基因组智能分析平台

<p align="center">
  <img src="https://img.shields.io/badge/version-1.0.0-blue" alt="Version">
  <img src="https://img.shields.io/badge/python-≥3.10-blue" alt="Python">
  <img src="https://img.shields.io/badge/license-MIT-green" alt="License">
  <img src="https://img.shields.io/badge/status-active-brightgreen" alt="Status">
  <img src="https://img.shields.io/badge/genome_build-hg38|hg19-blue" alt="Genome Build">
</p>

<p align="center">
  <strong>AI 驱动的基因组变异分析 · 注释管道 · 致病性预测 · 临床基因组学</strong>
</p>

---

## 目录

- [项目概述](#项目概述)
- [为什么选择 GeneSight AI](#为什么选择-genesight-ai)
- [系统架构](#系统架构)
- [核心功能](#核心功能)
- [快速开始](#快速开始)
- [分析管道](#分析管道)
- [注释数据库](#注释数据库)
- [CLI 参考](#cli-参考)
- [开发指南](#开发指南)
- [许可证](#许可证)

---

## 项目概述

**GeneSight AI** 是一个智能基因组变异分析平台，自动化变异检出结果分析的全流程工作流：从 VCF 解析、多数据库注释，到致病性预测和临床意义评估。

GeneSight AI 属于 `github-big-proj` 系列，与 BioOmics Bridge（proj3 — 生物数据集成）和 PharmaGuard（proj4 — 药物安全监控）相辅相成。它填补了原始基因组数据与临床决策支持之间的空白，提供可重现的 AI 驱动分析管道。

### 解决什么问题？

基因组变异解读是临床基因组学的瓶颈。一次全外显子组测序可产生数万个变异，每个变异都需要对照多个数据库（ClinVar、gnomAD、dbSNP、CADD、SIFT、PolyPhen）进行注释和致病性评估。人工解读容易出错、耗时且难以规模化。

GeneSight AI 通过以下方式应对这些挑战：

- **自动化 VCF 解析**：健壮的 VCF v4.0+ 解析器，支持质量过滤和区域提取。
- **多数据库注释**：单次运行集成 5+ 个注释数据库。
- **AI 致病性预测**：结合保守性评分、结构影响和群体频率的集成模型。
- **可重现管道**：基于种子的确定性执行，满足审计追踪要求。
- **临床报告生成**：结构化 JSON 和人类可读文本报告。

---

## 系统架构

```
┌──────────────────────────────────────────────────────────┐
│                  GeneSight AI CLI                         │
│  annotate  │  predict  │  analyze  │  list_dbs           │
└──────────────────────┬───────────────────────────────────┘
                       │
┌──────────────────────▼───────────────────────────────────┐
│               Analysis Engine（分析引擎）                  │
│  ┌──────────┐  ┌──────────┐  ┌──────────┐  ┌─────────┐ │
│  │ 加载 VCF │→ │ 变异注释 │→ │ 致病预测 │→ │ 报告生成│ │
│  └──────────┘  └──────────┘  └──────────┘  └─────────┘ │
└──────────────────────┬───────────────────────────────────┘
                       │
┌──────────────────────▼───────────────────────────────────┐
│               核心模块                                    │
│  ┌────────────┐  ┌────────────┐  ┌───────────────────┐ │
│  │ VCFLoader  │  │ Annotator  │  │ Predictor         │ │
│  │            │  │            │  │ (集成模型)         │ │
│  │ - 解析     │  │ - ClinVar  │  │                   │ │
│  │ - 过滤     │  │ - gnomAD   │  │ - 保守性评分      │ │
│  │ - 提取     │  │ - dbSNP    │  │ - 结构影响        │ │
│  │ - 统计     │  │ - CADD     │  │ - 群体频率        │ │
│  │            │  │ - SIFT     │  │ - 综合评分        │ │
│  └────────────┘  └────────────┘  └───────────────────┘ │
└──────────────────────────────────────────────────────────┘
```

---

## 核心功能

### 基础能力

| 功能 | 说明 |
|------|------|
| **VCF 解析** | 完整支持 VCF v4.0+，解析 INFO/FORMAT 字段 |
| **质量过滤** | 按 QUAL 评分、深度（DP）、等位基因频率（AF）过滤 |
| **区域提取** | 按染色体和基因组范围提取变异 |
| **多数据库注释** | ClinVar、gnomAD、dbSNP、CADD、SIFT、PolyPhen-2 |
| **致病性预测** | 集成保守性、结构影响和群体频率特征的评分 |
| **确定性执行** | 基于种子的可重现性，满足合规要求 |
| **临床报告** | 结构化 JSON 输出和人类可读摘要 |
| **CLI 界面** | `annotate`、`predict`、`analyze`、`list_dbs` 命令 |

### 高级功能

- **缓存管理**：针对重叠数据集的重复运行提供注释缓存
- **可解释性**：每个致病性预测的特征贡献分解
- **基因组版本支持**：hg19 和 hg38 基因组版本
- **批量处理**：并行变异注释和预测

---

## 快速开始

### 环境要求

- Python 3.10+
- pip

### 安装

```bash
git clone https://github.com/lanekingkong/github-big-proj7.git
cd github-big-proj7

# 安装所有依赖
pip install -e ".[all]"
```

### 首次分析

```bash
# 完整管道：加载 → 注释 → 预测 → 报告
genesight analyze patient_sample.vcf --output results.json

# 分步执行
genesight annotate patient_sample.vcf --output annotated.json
genesight predict annotated.json --output predictions.json
genesight list_dbs
```

### 示例输出

```json
{
  "total_variants": 45823,
  "annotated": 45823,
  "pathogenicity": 45823,
  "clinically_significant": 12,
  "summary": {
    "pathogenic": 3,
    "likely_pathogenic": 5,
    "uncertain_significance": 4
  }
}
```

---

## 分析管道

### 1. VCF 加载

```python
from genesight.core.loader import VCFLoader

loader = VCFLoader("sample.vcf", min_quality=30.0)
variants = loader.load()
print(f"已加载 {len(variants)} 个变异")

# 提取特定区域
subset = loader.load_region("chr1", 1000000, 2000000)
```

### 2. 变异注释

```python
from genesight.core.annotator import VariantAnnotator

annotator = VariantAnnotator()
annotations = annotator.annotate_batch(variants)

for variant_id, ann in annotations.items():
    print(f"{variant_id}: {ann.gene_name} — {ann.clinvar_significance}")
```

### 3. 致病性预测

```python
from genesight.core.predictor import PathogenicityPredictor

predictor = PathogenicityPredictor()
predictions = predictor.predict_batch(variants)

for result in predictions:
    print(f"{result.variant_id}: {result.label} (分值: {result.score:.3f})")
```

### 4. 完整管道

```python
from genesight.core.engine import AnalysisEngine

engine = AnalysisEngine(genome_build="hg38")
result = engine.run_full_pipeline("sample.vcf", output_path="report.json")

print(f"分析完成：处理了 {result.total_variants} 个变异")
print(f"临床显著变异：{result.clinically_significant}")
```

---

## 注释数据库

| 数据库 | 版本 | 说明 | 证据类型 |
|--------|------|------|----------|
| **ClinVar** | 最新 | NCBI 临床变异解读 | 临床断言、审核状态 |
| **gnomAD** | v3.1 | 基因组聚合数据库 — 群体等位基因频率 | 分祖先群体频率 |
| **dbSNP** | b156 | NCBI SNP 数据库 — 变异标识符 | rsID 交叉引用 |
| **CADD** | v1.6 | 组合注释依赖缺失 — 有害性评分 | Phred 标度 C-score |
| **SIFT** | 6.2.1 | 不耐受排序 — 蛋白功能预测 | 0-1 评分（≤0.05 为有害） |
| **PolyPhen-2** | 2.2.3 | 多态性表型 — 结构影响预测 | HumDiv/HumVar 模型 |

---

## CLI 参考

```bash
# 从 VCF 注释变异
genesight annotate <input.vcf> [--output annotated.json] [--min-quality 30]

# 预测致病性
genesight predict <annotated.json> [--output predictions.json]

# 完整分析管道
genesight analyze <input.vcf> [--output report.json] [--genome-build hg38]

# 列出可用注释数据库
genesight list_dbs
```

### 常用选项

| 选项 | 说明 | 默认值 |
|------|------|--------|
| `--output` | 输出文件路径（JSON） | stdout |
| `--min-quality` | 最低 QUAL 评分过滤 | 0 |
| `--genome-build` | 参考基因组版本 | hg38 |
| `--seed` | 可重现性的随机种子 | 42 |

---

## 开发指南

### 项目结构

```
github_big_proj7/
├── src/
│   └── genesight/
│       ├── __init__.py          # 包导出
│       ├── cli.py               # CLI 入口（annotate/predict/analyze/list_dbs）
│       └── core/
│           ├── __init__.py      # 核心模块导出
│           ├── models.py        # 领域模型（VariantRecord, AnnotationSet 等）
│           ├── engine.py        # AnalysisEngine — 完整管道编排器
│           ├── loader.py        # VCFLoader — VCF 解析与过滤
│           ├── annotator.py     # VariantAnnotator — 多数据库注释
│           └── predictor.py     # PathogenicityPredictor — 集成评分
├── tests/
│   ├── __init__.py
│   ├── conftest.py
│   └── test_core.py             # 单元和集成测试
├── pyproject.toml               # 项目元数据和依赖
├── LICENSE                      # MIT 许可证
├── .gitignore
├── README.md                    # 英文文档
└── README_CN.md                 # 中文文档
```

### 运行测试

```bash
pip install -e ".[dev]"
pytest tests/ -v
pytest tests/ -v --cov=genesight --cov-report=html
```

### 添加新的注释数据库

1. 在 `VariantAnnotator.list_databases()` 中添加数据库元数据
2. 在 `_simulate_annotation()` 中扩展新数据库的注释逻辑
3. 添加新数据库的测试用例
4. 更新本 README 的注释数据库表格

---

## 许可证

本项目基于 MIT 许可证发布。详见 [LICENSE](LICENSE)。

---

<p align="center">
  <strong>GeneSight AI</strong> — <a href="https://github.com/lanekingkong">lanekingkong</a> 的 github-big-proj 生态系统项目
</p>
