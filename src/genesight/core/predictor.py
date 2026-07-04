"""
GeneSight Pathogenicity Predictor — Ensemble model for variant pathogenicity.

Combines multiple in silico scores (SIFT, PolyPhen, CADD) with
conservation and structural features to predict variant pathogenicity
using a simulated ensemble scoring model.
"""

from __future__ import annotations

import math
import random
from typing import Any, Callable, Dict, List, Optional

from genesight.core.models import (
    VariantRecord,
    PathogenicityResult,
    VariantType,
    ImpactLevel,
    ClinicalSignificance,
)


class PathogenicityPredictor:
    """
    Ensemble pathogenicity prediction using multiple evidence sources.

    Combines:
    - Sequence conservation (phastCons, phyloP)
    - In silico scores (SIFT, PolyPhen, CADD)
    - Variant type and consequence
    - Population frequency
    """

    MODEL_NAMES = [
        "GeneSight-Ensemble-v1",
        "GeneSight-CADD-Boost-v1",
        "GeneSight-DeepVar-v1",
    ]

    def __init__(self, seed: int = 42):
        self._rng = random.Random(seed)
        self._prediction_cache: Dict[str, PathogenicityResult] = {}

        # Feature weights (simulated for realistic scoring)
        self._weights = {
            "consequence_impact": 0.35,
            "conservation": 0.20,
            "population_rarity": 0.15,
            "sift_score": 0.10,
            "polyphen_score": 0.10,
            "cadd_score": 0.10,
        }

    def predict_batch(
        self,
        variants: list[VariantRecord],
        model: str = "GeneSight-Ensemble-v1",
        progress_callback: Optional[Callable[[], None]] = None,
    ) -> list[PathogenicityResult]:
        """Predict pathogenicity for a batch of variants."""
        results: list[PathogenicityResult] = []
        for variant in variants:
            vid = variant.variant_id
            if vid in self._prediction_cache:
                results.append(self._prediction_cache[vid])
            else:
                result = self._predict_one(variant, model)
                self._prediction_cache[vid] = result
                results.append(result)
            if progress_callback:
                progress_callback()
        return results

    def predict_single(self, variant: VariantRecord) -> PathogenicityResult:
        """Predict pathogenicity for a single variant."""
        return self._predict_one(variant)

    def _predict_one(
        self,
        variant: VariantRecord,
        model: str = "GeneSight-Ensemble-v1",
    ) -> PathogenicityResult:
        """Compute pathogenicity score for a single variant."""
        features = self._extract_features(variant)
        score = self._compute_score(features, model)

        # Convert continuous score to label
        if score >= 0.7:
            label = "pathogenic"
        elif score >= 0.3:
            label = "uncertain"
        else:
            label = "benign"

        confidence = min(1.0, abs(score - 0.5) * 2.0)

        return PathogenicityResult(
            variant_id=variant.variant_id,
            score=round(score, 4),
            label=label,
            model_name=model,
            confidence=round(confidence, 4),
            features=features,
        )

    def _extract_features(self, variant: VariantRecord) -> Dict[str, float]:
        """Extract numeric features from a variant for scoring."""
        features: Dict[str, float] = {}

        # Variant type impact
        vt_impact = {
            VariantType.SNP: 0.3,
            VariantType.MNP: 0.4,
            VariantType.INS: 0.55,
            VariantType.DEL: 0.6,
            VariantType.COMPLEX: 0.7,
            VariantType.SV: 0.75,
            VariantType.CNV: 0.65,
        }
        features["consequence_impact"] = vt_impact.get(variant.variant_type, 0.3)

        # Conservation (simulated from position)
        seed = hash(f"{variant.chrom}:{variant.pos}") % 1000
        features["conservation"] = round(0.1 + (seed / 1000.0) * 0.9, 3)

        # Population rarity (novel variants more likely pathogenic)
        features["population_rarity"] = 0.8 if variant.id == "." else 0.2

        # Simulated in silico scores
        seed2 = hash(f"{variant.ref}:{variant.alt}") % 100
        features["sift_score"] = round(1.0 - (seed2 / 100.0) * 0.8, 3)
        features["polyphen_score"] = round(0.1 + (seed2 / 100.0) * 0.9, 3)
        features["cadd_score"] = round(seed2 / 2.0 + self._rng.gauss(5, 3), 1)

        return features

    def _compute_score(self, features: Dict[str, float], model: str) -> float:
        """Compute ensemble pathogenicity score from features."""
        raw_score = sum(
            self._weights.get(key, 0.1) * value
            for key, value in features.items()
            if key in self._weights
        )

        # Apply sigmoid to keep in [0, 1]
        score = 1.0 / (1.0 + math.exp(-(raw_score - 0.3) * 6))

        # Add small model-specific noise
        model_seed = hash(model) % 100
        noise = self._rng.gauss(0, 0.03)
        score = max(0.0, min(1.0, score + noise))

        return score

    def explain(self, variant: VariantRecord) -> Dict[str, Any]:
        """Provide a human-readable explanation of the prediction."""
        result = self._predict_one(variant)
        features = result.features

        explanations = []
        if features.get("consequence_impact", 0) > 0.5:
            explanations.append(f"High-impact variant type ({variant.variant_type.value})")
        if features.get("conservation", 0) > 0.7:
            explanations.append("Highly conserved genomic position")
        if features.get("population_rarity", 0) > 0.5:
            explanations.append("Rare or novel variant (absent from population databases)")
        if features.get("sift_score", 0) < 0.05:
            explanations.append("SIFT predicts damaging (score < 0.05)")
        if features.get("polyphen_score", 0) > 0.9:
            explanations.append("PolyPhen predicts probably damaging (score > 0.9)")

        return {
            "variant_id": variant.variant_id,
            "score": result.score,
            "label": result.label,
            "confidence": result.confidence,
            "explanations": explanations or ["Insufficient evidence for strong prediction"],
            "features": features,
        }
