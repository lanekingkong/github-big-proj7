"""
GeneSight AI: Genomic Intelligence & Variant Analysis Platform.

AI-powered variant annotation, pathogenicity prediction, and
functional genomics analysis for precision medicine.
"""

__version__ = "1.0.0"
__author__ = "lanekingkong"
__license__ = "MIT"

from genesight.core.engine import AnalysisEngine
from genesight.core.models import VariantRecord, AnalysisResult, AnnotationSet
from genesight.core.annotator import VariantAnnotator
from genesight.core.predictor import PathogenicityPredictor

__all__ = [
    "AnalysisEngine",
    "VariantRecord",
    "AnalysisResult",
    "AnnotationSet",
    "VariantAnnotator",
    "PathogenicityPredictor",
]
