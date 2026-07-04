"""
GeneSight Analysis Engine — Full genomic analysis pipeline.

Orchestrates variant loading, annotation, pathogenicity prediction,
and result aggregation.
"""

from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, Optional

from genesight.core.models import (
    VariantRecord,
    AnnotationSet,
    PathogenicityResult,
    AnalysisResult,
    ImpactLevel,
    ClinicalSignificance,
)
from genesight.core.loader import VCFLoader
from genesight.core.annotator import VariantAnnotator
from genesight.core.predictor import PathogenicityPredictor


class AnalysisEngine:
    """Main analysis engine for genomic variant data."""

    def __init__(self, genome_build: str = "hg38"):
        self.genome_build = genome_build
        self.annotator = VariantAnnotator(genome=genome_build)
        self.predictor = PathogenicityPredictor()

    def run_full_pipeline(
        self,
        vcf_path: str,
        output_path: Optional[str] = None,
        annotate: bool = True,
        predict: bool = True,
    ) -> AnalysisResult:
        """
        Run the complete analysis pipeline on a VCF file.

        Steps:
        1. Load variants from VCF
        2. Annotate variants with gene, consequence, population frequency
        3. Predict pathogenicity scores
        4. Aggregate results
        """
        # Step 1: Load
        loader = VCFLoader(vcf_path, genome=self.genome_build)
        variants = loader.load()
        total = len(variants)

        if total == 0:
            return AnalysisResult(
                total_variants=0,
                warnings=["No variants found in VCF file."],
            )

        # Step 2: Annotate (if enabled)
        annotations: Dict[str, AnnotationSet] = {}
        if annotate:
            annotations = self.annotator.annotate_batch(variants)

        # Step 3: Predict (if enabled)
        pathogenicity: list[PathogenicityResult] = []
        if predict:
            pathogenicity = self.predictor.predict_batch(variants)

        # Step 4: Aggregate
        novel = sum(1 for v in variants if v.id == ".")
        clinically_significant = sum(
            1 for a in annotations.values()
            if a.clinvar_significance in (
                ClinicalSignificance.PATHOGENIC,
                ClinicalSignificance.LIKELY_PATHOGENIC,
            )
        )
        high_impact = sum(1 for a in annotations.values() if a.impact == ImpactLevel.HIGH)

        # Build summary stats
        variant_types = {}
        for v in variants:
            vt = v.variant_type.value
            variant_types[vt] = variant_types.get(vt, 0) + 1

        result = AnalysisResult(
            total_variants=total,
            novel_variants=novel,
            clinically_significant=clinically_significant,
            high_impact=high_impact,
            annotated=[a.summary() for a in annotations.values()],
            pathogenicity=[p.to_dict() for p in pathogenicity],
            summary_stats={
                "variant_types": variant_types,
                "mean_quality": sum(v.qual for v in variants) / total if total > 0 else 0,
            },
        )

        # Export if output path provided
        if output_path:
            output_path_obj = Path(output_path)
            with open(output_path_obj, "w", encoding="utf-8") as f:
                json.dump(self._serialize_result(result), f, indent=2, default=str)

        return result

    def _serialize_result(self, result: AnalysisResult) -> Dict[str, Any]:
        """Convert AnalysisResult to a JSON-serializable dict."""
        return {
            "total_variants": result.total_variants,
            "novel_variants": result.novel_variants,
            "clinically_significant": result.clinically_significant,
            "high_impact": result.high_impact,
            "annotated": result.annotated,
            "pathogenicity": result.pathogenicity,
            "summary_stats": result.summary_stats,
            "warnings": result.warnings,
        }
