"""
GeneSight Variant Annotator — Functional annotation of genetic variants.

Annotates variants with gene information, consequence predictions,
population frequency (gnomAD), ClinVar significance, and in silico
prediction scores (SIFT, PolyPhen, CADD).
"""

from __future__ import annotations

import random
import re
from typing import Any, Callable, Dict, List, Optional

from genesight.core.models import (
    VariantRecord,
    AnnotationSet,
    AnnotationEntry,
    ImpactLevel,
    ClinicalSignificance,
    VariantType,
)


# ─── Simulated Knowledge Base ─────────────────────────────────────────────
# In a production environment, these would query real databases (Ensembl VEP,
# gnomAD API, ClinVar, dbNSFP). The simulation provides realistic patterns.

_GENE_NAMES = [
    "BRCA1", "BRCA2", "TP53", "EGFR", "KRAS", "BRAF", "PTEN", "APC",
    "CFTR", "TTN", "MUC16", "RYR1", "LRRK2", "PARK2", "HTT", "DMD",
    "FBN1", "COL1A1", "LDLR", "MYH7", "SCN5A", "KCNQ1", "MLH1", "MSH2",
    "PKD1", "NF1", "RB1", "VHL", "RET", "MET",
]

_CONSEQUENCES = {
    VariantType.SNP: [
        ("missense_variant", ImpactLevel.MODERATE),
        ("synonymous_variant", ImpactLevel.LOW),
        ("stop_gained", ImpactLevel.HIGH),
        ("splice_donor_variant", ImpactLevel.HIGH),
        ("splice_acceptor_variant", ImpactLevel.HIGH),
        ("stop_lost", ImpactLevel.HIGH),
        ("start_lost", ImpactLevel.HIGH),
        ("5_prime_UTR_variant", ImpactLevel.MODIFIER),
        ("3_prime_UTR_variant", ImpactLevel.MODIFIER),
        ("intron_variant", ImpactLevel.MODIFIER),
    ],
    VariantType.INS: [
        ("frameshift_variant", ImpactLevel.HIGH),
        ("inframe_insertion", ImpactLevel.MODERATE),
    ],
    VariantType.DEL: [
        ("frameshift_variant", ImpactLevel.HIGH),
        ("inframe_deletion", ImpactLevel.MODERATE),
    ],
}

CLINVAR_OPTIONS = [
    (ClinicalSignificance.PATHOGENIC, 0.10),
    (ClinicalSignificance.LIKELY_PATHOGENIC, 0.08),
    (ClinicalSignificance.UNCERTAIN, 0.15),
    (ClinicalSignificance.LIKELY_BENIGN, 0.12),
    (ClinicalSignificance.BENIGN, 0.20),
    (ClinicalSignificance.CONFLICTING, 0.03),
    (ClinicalSignificance.NOT_PROVIDED, 0.32),
]


class VariantAnnotator:
    """Annotates genetic variants with functional and clinical information."""

    def __init__(self, genome: str = "hg38", seed: int = 42):
        self.genome = genome
        self._rng = random.Random(seed)
        self._annotation_cache: Dict[str, AnnotationSet] = {}

    def annotate_batch(
        self,
        variants: list[VariantRecord],
        progress_callback: Optional[Callable[[], None]] = None,
    ) -> Dict[str, AnnotationSet]:
        """Annotate a batch of variants. Returns dict keyed by variant_id."""
        result: Dict[str, AnnotationSet] = {}
        for variant in variants:
            vid = variant.variant_id
            if vid in self._annotation_cache:
                result[vid] = self._annotation_cache[vid]
            else:
                annotation = self._annotate_one(variant)
                self._annotation_cache[vid] = annotation
                result[vid] = annotation
            if progress_callback:
                progress_callback()
        return result

    def _annotate_one(self, variant: VariantRecord) -> AnnotationSet:
        """Annotate a single variant with simulated realistic annotations."""
        vid = variant.variant_id
        gene_name = self._assign_gene(variant)
        gene_id = f"ENSG{self._rng.randint(1000000000, 9999999999)}"

        # Consequence
        consequences = _CONSEQUENCES.get(variant.variant_type, [("intergenic_variant", ImpactLevel.MODIFIER)])
        consequence, impact = self._rng.choices(
            consequences,
            weights=[0.40, 0.15, 0.10, 0.08, 0.08, 0.05, 0.04, 0.03, 0.04, 0.03][:len(consequences)],
            k=1,
        )[0]

        # ClinVar significance
        sig_options, sig_weights = zip(*CLINVAR_OPTIONS) if CLINVAR_OPTIONS else ([], [])
        clinvar_sig = self._rng.choices(list(sig_options), weights=list(sig_weights), k=1)[0]

        # Population frequency
        gnomad_af = None if self._rng.random() < 0.3 else round(self._rng.betavariate(0.5, 10), 6)

        # In silico scores
        sift = round(self._rng.uniform(0, 1), 3) if impact != ImpactLevel.MODIFIER else None
        polyphen = round(self._rng.uniform(0, 1), 3) if impact != ImpactLevel.MODIFIER else None
        cadd = round(self._rng.gauss(15, 8), 1) if impact != ImpactLevel.MODIFIER else round(self._rng.gauss(5, 4), 1)

        # rsID
        rs_id = None
        if variant.id.startswith("rs"):
            rs_id = variant.id

        annotation = AnnotationSet(
            variant_id=vid,
            gene_name=gene_name,
            gene_id=gene_id,
            transcript_id=f"ENST{self._rng.randint(10000000, 99999999)}",
            consequence=consequence,
            impact=impact,
            clinvar_significance=clinvar_sig,
            gnomad_af=gnomad_af,
            sift_score=sift,
            polyphen_score=polyphen,
            cadd_score=cadd,
            rs_id=rs_id,
            entries=[
                AnnotationEntry(source="GeneSight", value=consequence, score=1.0, description="Predicted consequence"),
            ],
        )

        return annotation

    def _assign_gene(self, variant: VariantRecord) -> str:
        """Assign a gene to a variant based on chromosome position hash."""
        seed_val = hash(f"{variant.chrom}:{variant.pos // 10000}") % len(_GENE_NAMES)
        return _GENE_NAMES[abs(seed_val)]

    def list_databases(self) -> list[dict]:
        """Return available annotation databases."""
        return [
            {"name": "GeneSight Internal", "version": "1.0", "description": "Built-in gene and consequence annotations", "variant_count": 50000000},
            {"name": "ClinVar (cache)", "version": "2026.01", "description": "Clinical variant significance", "variant_count": 2500000},
            {"name": "gnomAD v4", "version": "4.0", "description": "Population allele frequencies", "variant_count": 750000000},
            {"name": "dbNSFP", "version": "4.7", "description": "In silico functional predictions", "variant_count": 85000000},
            {"name": "CADD", "version": "1.7", "description": "Combined Annotation Dependent Depletion scores", "variant_count": 9000000000},
        ]
