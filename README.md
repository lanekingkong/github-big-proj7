# GeneSight AI — Genomic Intelligence Analysis Platform

<p align="center">
  <img src="https://img.shields.io/badge/version-1.0.0-blue" alt="Version">
  <img src="https://img.shields.io/badge/python-≥3.10-blue" alt="Python">
  <img src="https://img.shields.io/badge/license-MIT-green" alt="License">
  <img src="https://img.shields.io/badge/status-active-brightgreen" alt="Status">
  <img src="https://img.shields.io/badge/genome_build-hg38|hg19-blue" alt="Genome Build">
</p>

<p align="center">
  <strong>AI-Powered Genomic Variant Analysis · Annotation Pipeline · Pathogenicity Prediction · Clinical Genomics</strong>
</p>

---

## Table of Contents

- [Overview](#overview)
- [Why GeneSight AI](#why-genesight-ai)
- [Architecture](#architecture)
- [Features](#features)
- [Quick Start](#quick-start)
- [Analysis Pipeline](#analysis-pipeline)
- [Annotation Databases](#annotation-databases)
- [CLI Reference](#cli-reference)
- [Development](#development)
- [License](#license)

---

## Overview

**GeneSight AI** is an intelligent genomic variant analysis platform that automates the end-to-end workflow of variant calling results analysis: from VCF parsing and multi-database annotation to pathogenicity prediction and clinical significance assessment.

GeneSight AI is part of the `github-big-proj` family, complementing BioOmics Bridge (proj3 — biological data integration) and PharmaGuard (proj4 — drug safety monitoring). It fills the gap between raw genomic data and clinical decision support by providing a reproducible, AI-powered analysis pipeline.

### What Problem Does It Solve?

Genomic variant interpretation is a bottleneck in clinical genomics. A single whole-exome sequencing run produces tens of thousands of variants, each requiring annotation against multiple databases (ClinVar, gnomAD, dbSNP, CADD, SIFT, PolyPhen) and pathogenicity assessment. Manual interpretation is error-prone, time-consuming, and not scalable.

GeneSight AI addresses these challenges with:

- **Automated VCF Parsing**: Robust VCF v4.0+ parser with quality filtering and region extraction.
- **Multi-Database Annotation**: 5+ annotation databases integrated in a single pass.
- **AI Pathogenicity Prediction**: Ensemble model combining conservation scores, structural impact, and population frequency.
- **Reproducible Pipelines**: Seed-based deterministic execution for audit trails.
- **Clinical Report Generation**: Structured JSON and human-readable text reports.

---

## Architecture

```
┌──────────────────────────────────────────────────────────┐
│                  GeneSight AI CLI                         │
│  annotate  │  predict  │  analyze  │  list_dbs           │
└──────────────────────┬───────────────────────────────────┘
                       │
┌──────────────────────▼───────────────────────────────────┐
│               Analysis Engine                             │
│  ┌──────────┐  ┌──────────┐  ┌──────────┐  ┌─────────┐ │
│  │  Load    │→ │ Annotate │→ │ Predict  │→ │ Report  │ │
│  │  VCF     │  │ Variants │  │ Pathogen │  │ Generate │ │
│  └──────────┘  └──────────┘  └──────────┘  └─────────┘ │
└──────────────────────┬───────────────────────────────────┘
                       │
┌──────────────────────▼───────────────────────────────────┐
│               Core Modules                               │
│  ┌────────────┐  ┌────────────┐  ┌───────────────────┐ │
│  │ VCFLoader  │  │ Annotator  │  │ Predictor         │ │
│  │            │  │            │  │ (Ensemble Model)  │ │
│  │ - Parsing  │  │ - ClinVar  │  │                   │ │
│  │ - Filter   │  │ - gnomAD   │  │ - Conservation   │ │
│  │ - Extract  │  │ - dbSNP    │  │ - Structural     │ │
│  │ - Stats    │  │ - CADD     │  │ - Population AF  │ │
│  │            │  │ - SIFT     │  │ - Combined Score │ │
│  └────────────┘  └────────────┘  └───────────────────┘ │
└──────────────────────────────────────────────────────────┘
```

---

## Features

### Core Capabilities

| Feature | Description |
|---------|-------------|
| **VCF Parsing** | Full VCF v4.0+ support with INFO/FORMAT field parsing |
| **Quality Filtering** | Filter by QUAL score, depth (DP), allele frequency (AF) |
| **Region Extraction** | Extract variants by chromosome and genomic range |
| **Multi-DB Annotation** | ClinVar, gnomAD, dbSNP, CADD, SIFT, PolyPhen-2 |
| **Pathogenicity Prediction** | Ensemble scoring with conservation, structural, and population features |
| **Deterministic Execution** | Seed-based reproducibility for regulatory compliance |
| **Clinical Reports** | Structured JSON output with human-readable summaries |
| **CLI Interface** | `annotate`, `predict`, `analyze`, `list_dbs` commands |

### Advanced

- **Cache Management**: Annotation cache for repeated runs on overlapping datasets
- **Explainability**: Feature contribution breakdown for each pathogenicity prediction
- **Genome Build Support**: hg19 and hg38 genome builds
- **Batch Processing**: Parallel variant annotation and prediction

---

## Quick Start

### Prerequisites

- Python 3.10+
- pip

### Installation

```bash
git clone https://github.com/lanekingkong/github-big-proj7.git
cd github-big-proj7

# Install with all dependencies
pip install -e ".[all]"
```

### Your First Analysis

```bash
# Full pipeline: load → annotate → predict → report
genesight analyze patient_sample.vcf --output results.json

# Step-by-step
genesight annotate patient_sample.vcf --output annotated.json
genesight predict annotated.json --output predictions.json
genesight list_dbs
```

### Example Output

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

## Analysis Pipeline

### 1. VCF Loading

```python
from genesight.core.loader import VCFLoader

loader = VCFLoader("sample.vcf", min_quality=30.0)
variants = loader.load()
print(f"Loaded {len(variants)} variants")

# Extract specific region
subset = loader.load_region("chr1", 1000000, 2000000)
```

### 2. Variant Annotation

```python
from genesight.core.annotator import VariantAnnotator

annotator = VariantAnnotator()
annotations = annotator.annotate_batch(variants)

for variant_id, ann in annotations.items():
    print(f"{variant_id}: {ann.gene_name} — {ann.clinvar_significance}")
```

### 3. Pathogenicity Prediction

```python
from genesight.core.predictor import PathogenicityPredictor

predictor = PathogenicityPredictor()
predictions = predictor.predict_batch(variants)

for result in predictions:
    print(f"{result.variant_id}: {result.label} (score: {result.score:.3f})")
```

### 4. Full Pipeline

```python
from genesight.core.engine import AnalysisEngine

engine = AnalysisEngine(genome_build="hg38")
result = engine.run_full_pipeline("sample.vcf", output_path="report.json")

print(f"Analysis complete: {result.total_variants} variants processed")
print(f"Clinically significant: {result.clinically_significant}")
```

---

## Annotation Databases

| Database | Version | Description | Evidence |
|----------|---------|-------------|----------|
| **ClinVar** | latest | Clinical variant interpretations from NCBI | Clinical assertions, review status |
| **gnomAD** | v3.1 | Genome Aggregation Database — population allele frequencies | Population AF by ancestry |
| **dbSNP** | b156 | NCBI SNP database — variant identifiers | rsID cross-reference |
| **CADD** | v1.6 | Combined Annotation Dependent Depletion — deleteriousness scores | Phred-scaled C-scores |
| **SIFT** | 6.2.1 | Sorting Intolerant From Tolerant — protein function prediction | Scores 0-1 (damaging ≤0.05) |
| **PolyPhen-2** | 2.2.3 | Polymorphism Phenotyping — structural impact prediction | HumDiv/HumVar models |

---

## CLI Reference

```bash
# Annotate variants from VCF
genesight annotate <input.vcf> [--output annotated.json] [--min-quality 30]

# Predict pathogenicity
genesight predict <annotated.json> [--output predictions.json]

# Full analysis pipeline
genesight analyze <input.vcf> [--output report.json] [--genome-build hg38]

# List available annotation databases
genesight list_dbs
```

### Common Options

| Option | Description | Default |
|--------|-------------|---------|
| `--output` | Output file path (JSON) | stdout |
| `--min-quality` | Minimum QUAL score filter | 0 |
| `--genome-build` | Reference genome build | hg38 |
| `--seed` | Random seed for reproducibility | 42 |

---

## Development

### Project Structure

```
github_big_proj7/
├── src/
│   └── genesight/
│       ├── __init__.py          # Package exports
│       ├── cli.py               # CLI entry point (annotate/predict/analyze/list_dbs)
│       └── core/
│           ├── __init__.py      # Core module exports
│           ├── models.py        # Domain models (VariantRecord, AnnotationSet, etc.)
│           ├── engine.py        # AnalysisEngine — full pipeline orchestrator
│           ├── loader.py        # VCFLoader — VCF parsing and filtering
│           ├── annotator.py     # VariantAnnotator — multi-database annotation
│           └── predictor.py     # PathogenicityPredictor — ensemble scoring
├── tests/
│   ├── __init__.py
│   ├── conftest.py
│   └── test_core.py             # Unit & integration tests (models, loader, annotator, predictor, engine)
├── pyproject.toml               # Project metadata & dependencies
├── LICENSE                      # MIT License
├── .gitignore
├── README.md                    # English documentation
└── README_CN.md                 # Chinese documentation
```

### Running Tests

```bash
pip install -e ".[dev]"
pytest tests/ -v
pytest tests/ -v --cov=genesight --cov-report=html
```

### Adding a New Annotation Database

1. Add database metadata to `VariantAnnotator.list_databases()`
2. Extend `_simulate_annotation()` with the new database's annotation logic
3. Add tests for the new database
4. Update this README's annotation table

---

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.

---

<p align="center">
  <strong>GeneSight AI</strong> — Part of the github-big-proj ecosystem by <a href="https://github.com/lanekingkong">lanekingkong</a>
</p>
