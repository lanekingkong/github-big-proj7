"""Tests for GeneSight AI - Variant models, loader, annotator, and predictor."""

import tempfile
from pathlib import Path

import pytest

from genesight.core.models import (
    VariantRecord,
    AnnotationSet,
    AnnotationEntry,
    PathogenicityResult,
    AnalysisResult,
    VariantType,
    ClinicalSignificance,
    ImpactLevel,
)
from genesight.core.loader import VCFLoader
from genesight.core.annotator import VariantAnnotator
from genesight.core.predictor import PathogenicityPredictor
from genesight.core.engine import AnalysisEngine


# ─── Fixtures ────────────────────────────────────────────────────────────

SAMPLE_VCF = """##fileformat=VCFv4.2
##source=TestPipeline
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE
1	12345	rs123	A	G	100	PASS	DP=50	GT:DP	0/1:50
1	67890	.	C	T	85	PASS	DP=30	GT:DP	0/1:30
2	54321	rs456	G	A	200	PASS	DP=75	GT:DP	1/1:75
X	11111	rs789	T	C	50	PASS	DP=20	GT:DP	0/1:20
"""


@pytest.fixture
def vcf_file():
    """Create a temporary VCF file for testing."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".vcf", delete=False) as f:
        f.write(SAMPLE_VCF)
        return f.name


@pytest.fixture
def sample_variant():
    """Create a sample variant for testing."""
    return VariantRecord(
        chrom="1",
        pos=12345,
        id="rs123",
        ref="A",
        alt="G",
        qual=100.0,
        filter_status="PASS",
        info={"DP": 50, "AF": 0.5},
        genotype="0/1",
    )


# ─── Model Tests ─────────────────────────────────────────────────────────

class TestVariantRecord:
    """Tests for VariantRecord model."""

    def test_variant_id(self, sample_variant):
        assert sample_variant.variant_id == "1-12345-A-G"

    def test_snp_type(self, sample_variant):
        assert sample_variant.variant_type == VariantType.SNP

    def test_insertion_type(self):
        variant = VariantRecord(chrom="1", pos=100, ref="A", alt="ATCG")
        assert variant.variant_type == VariantType.INS

    def test_deletion_type(self):
        variant = VariantRecord(chrom="1", pos=100, ref="ATCG", alt="A")
        assert variant.variant_type == VariantType.DEL

    def test_novel_variant(self):
        variant = VariantRecord(chrom="1", pos=67890, id=".", ref="C", alt="T")
        assert variant.id == "."


class TestAnnotationSet:
    """Tests for AnnotationSet."""

    def test_summary(self):
        ann = AnnotationSet(
            variant_id="1-12345-A-G",
            gene_name="BRCA1",
            consequence="missense_variant",
            impact=ImpactLevel.MODERATE,
            clinvar_significance=ClinicalSignificance.PATHOGENIC,
            gnomad_af=0.001,
            sift_score=0.01,
            polyphen_score=0.95,
            cadd_score=24.5,
        )
        summary = ann.summary()
        assert summary["gene"] == "BRCA1"
        assert summary["impact"] == "MODERATE"
        assert summary["clinvar"] == "pathogenic"


class TestPathogenicityResult:
    """Tests for PathogenicityResult."""

    def test_to_dict(self):
        result = PathogenicityResult(
            variant_id="1-12345-A-G",
            score=0.85,
            label="pathogenic",
            model_name="GeneSight-Ensemble-v1",
            confidence=0.92,
            features={"conservation": 0.8},
        )
        d = result.to_dict()
        assert d["pathogenicity_score"] == 0.85
        assert d["prediction"] == "pathogenic"


# ─── Loader Tests ────────────────────────────────────────────────────────

class TestVCFLoader:
    """Tests for VCFLoader."""

    def test_load_vcf(self, vcf_file):
        loader = VCFLoader(vcf_file)
        variants = loader.load()
        assert len(variants) == 4

    def test_load_with_quality_filter(self, vcf_file):
        loader = VCFLoader(vcf_file, min_quality=100.0)
        variants = loader.load()
        assert len(variants) == 2  # Only quality >= 100

    def test_load_region(self, vcf_file):
        loader = VCFLoader(vcf_file)
        variants = loader.load_region("1", 10000, 70000)
        assert len(variants) == 2  # chr1:12345 and chr1:67890

    def test_sample_names(self, vcf_file):
        loader = VCFLoader(vcf_file)
        loader.load()
        assert loader.get_sample_names() == ["SAMPLE"]

    def test_nonexistent_file(self):
        loader = VCFLoader("nonexistent.vcf")
        with pytest.raises(FileNotFoundError):
            loader.load()


# ─── Annotator Tests ─────────────────────────────────────────────────────

class TestVariantAnnotator:
    """Tests for VariantAnnotator."""

    def test_annotate_single(self, sample_variant):
        annotator = VariantAnnotator(seed=42)
        annotations = annotator.annotate_batch([sample_variant])
        assert len(annotations) == 1
        ann = annotations[sample_variant.variant_id]
        assert ann.gene_name is not None
        assert ann.consequence is not None
        assert ann.impact is not None

    def test_annotate_batch(self, vcf_file):
        loader = VCFLoader(vcf_file)
        variants = loader.load()
        annotator = VariantAnnotator(seed=42)
        annotations = annotator.annotate_batch(variants)
        assert len(annotations) == len(variants)

    def test_annotation_caching(self, sample_variant):
        """Second annotation should use cache."""
        annotator = VariantAnnotator(seed=42)
        result1 = annotator.annotate_batch([sample_variant])
        result2 = annotator.annotate_batch([sample_variant])
        # Same variant should produce same cached result
        ann1 = result1[sample_variant.variant_id]
        ann2 = result2[sample_variant.variant_id]
        assert ann1.gene_name == ann2.gene_name

    def test_list_databases(self):
        annotator = VariantAnnotator()
        dbs = annotator.list_databases()
        assert len(dbs) >= 3
        assert any("gnomAD" in db["name"] for db in dbs)


# ─── Predictor Tests ────────────────────────────────────────────────────

class TestPathogenicityPredictor:
    """Tests for PathogenicityPredictor."""

    def test_predict_single(self, sample_variant):
        predictor = PathogenicityPredictor(seed=42)
        result = predictor.predict_single(sample_variant)
        assert isinstance(result, PathogenicityResult)
        assert 0 <= result.score <= 1
        assert result.label in ("pathogenic", "benign", "uncertain")

    def test_predict_batch(self, vcf_file):
        loader = VCFLoader(vcf_file)
        variants = loader.load()
        predictor = PathogenicityPredictor(seed=42)
        results = predictor.predict_batch(variants)
        assert len(results) == len(variants)

    def test_explain(self, sample_variant):
        predictor = PathogenicityPredictor(seed=42)
        explanation = predictor.explain(sample_variant)
        assert "score" in explanation
        assert "label" in explanation
        assert "explanations" in explanation

    def test_deterministic(self, sample_variant):
        """Same seed should produce same results."""
        p1 = PathogenicityPredictor(seed=42)
        p2 = PathogenicityPredictor(seed=42)
        r1 = p1.predict_single(sample_variant)
        r2 = p2.predict_single(sample_variant)
        assert r1.score == r2.score


# ─── Engine Tests ───────────────────────────────────────────────────────

class TestAnalysisEngine:
    """Tests for AnalysisEngine."""

    def test_run_pipeline(self, vcf_file):
        engine = AnalysisEngine(genome_build="hg38")
        result = engine.run_full_pipeline(vcf_file)
        assert isinstance(result, AnalysisResult)
        assert result.total_variants == 4
        assert len(result.annotated) == 4
        assert len(result.pathogenicity) == 4

    def test_pipeline_deterministic(self, vcf_file):
        """Running twice should produce same results with same seed."""
        engine = AnalysisEngine()
        r1 = engine.run_full_pipeline(vcf_file)
        r2 = engine.run_full_pipeline(vcf_file)
        assert r1.total_variants == r2.total_variants
        assert r1.clinically_significant == r2.clinically_significant

    def test_export_results(self, vcf_file):
        """Test that results can be exported to JSON."""
        import json
        with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as f:
            output_path = f.name

        engine = AnalysisEngine()
        result = engine.run_full_pipeline(vcf_file, output_path=output_path)

        # Verify output file exists and is valid JSON
        with open(output_path, "r") as f:
            data = json.load(f)
        assert data["total_variants"] == 4

        Path(output_path).unlink(missing_ok=True)
