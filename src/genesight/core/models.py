"""
GeneSight AI Core Models — Genomic variant data models.

Defines the domain model: variant records, annotations, pathogenicity scores,
clinical significance, and analysis results.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional


class GenomicStrand(str, Enum):
    POSITIVE = "+"
    NEGATIVE = "-"
    UNKNOWN = "."


class VariantType(str, Enum):
    SNP = "SNP"
    INS = "INS"
    DEL = "DEL"
    MNP = "MNP"
    COMPLEX = "COMPLEX"
    SV = "SV"
    CNV = "CNV"


class ClinicalSignificance(str, Enum):
    PATHOGENIC = "pathogenic"
    LIKELY_PATHOGENIC = "likely_pathogenic"
    UNCERTAIN = "uncertain_significance"
    LIKELY_BENIGN = "likely_benign"
    BENIGN = "benign"
    CONFLICTING = "conflicting"
    NOT_PROVIDED = "not_provided"


class ImpactLevel(str, Enum):
    HIGH = "HIGH"
    MODERATE = "MODERATE"
    LOW = "LOW"
    MODIFIER = "MODIFIER"


@dataclass
class VariantRecord:
    """Represents a single genomic variant from a VCF record."""
    chrom: str
    pos: int
    id: str = "."
    ref: str = ""
    alt: str = ""
    qual: float = 0.0
    filter_status: str = "."
    info: Dict[str, Any] = field(default_factory=dict)
    genotype: Optional[str] = None
    
    @property
    def variant_id(self) -> str:
        """Generate a unique variant identifier."""
        return f"{self.chrom}-{self.pos}-{self.ref}-{self.alt}"

    @property
    def variant_type(self) -> VariantType:
        """Infer variant type from alleles."""
        if len(self.ref) == 1 and len(self.alt) == 1:
            return VariantType.SNP
        elif len(self.ref) < len(self.alt):
            return VariantType.INS
        elif len(self.ref) > len(self.alt):
            return VariantType.DEL
        elif len(self.ref) > 1 and len(self.alt) > 1:
            return VariantType.MNP
        return VariantType.COMPLEX

    def to_dict(self) -> Dict[str, Any]:
        return {
            "chrom": self.chrom,
            "pos": self.pos,
            "id": self.id,
            "ref": self.ref,
            "alt": self.alt,
            "qual": self.qual,
            "filter": self.filter_status,
            "variant_type": self.variant_type.value,
            "genotype": self.genotype,
            **self.info,
        }


@dataclass
class AnnotationEntry:
    """A single annotation record for a variant."""
    source: str
    value: str
    score: float = 0.0
    description: str = ""


@dataclass
class AnnotationSet:
    """Collection of annotations for a variant."""
    variant_id: str
    entries: List[AnnotationEntry] = field(default_factory=list)
    gene_name: Optional[str] = None
    gene_id: Optional[str] = None
    transcript_id: Optional[str] = None
    consequence: Optional[str] = None
    impact: ImpactLevel = ImpactLevel.MODIFIER
    clinvar_significance: ClinicalSignificance = ClinicalSignificance.NOT_PROVIDED
    gnomad_af: Optional[float] = None
    sift_score: Optional[float] = None
    polyphen_score: Optional[float] = None
    cadd_score: Optional[float] = None
    rs_id: Optional[str] = None

    def summary(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "gene": self.gene_name,
            "consequence": self.consequence,
            "impact": self.impact.value,
            "clinvar": self.clinvar_significance.value,
            "gnomad_af": self.gnomad_af,
            "sift": self.sift_score,
            "polyphen": self.polyphen_score,
            "cadd": self.cadd_score,
        }


@dataclass
class PathogenicityResult:
    """Pathogenicity prediction result."""
    variant_id: str
    score: float  # 0-1, higher = more pathogenic
    label: str  # "pathogenic" / "benign" / "uncertain"
    model_name: str
    confidence: float = 0.0
    features: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "pathogenicity_score": self.score,
            "prediction": self.label,
            "model": self.model_name,
            "confidence": self.confidence,
        }


@dataclass
class AnalysisResult:
    """Complete analysis result for a batch of variants."""
    total_variants: int
    novel_variants: int = 0
    clinically_significant: int = 0
    high_impact: int = 0
    annotated: List[Dict[str, Any]] = field(default_factory=list)
    pathogenicity: List[Dict[str, Any]] = field(default_factory=list)
    summary_stats: Dict[str, Any] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
