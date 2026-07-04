"""
GeneSight VCF Loader — Parse and load variant data from VCF files.

Supports VCF v4.0+ format with robust error handling and basic
quality filtering.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

from genesight.core.models import VariantRecord


class VCFLoader:
    """Loads and parses Variant Call Format (VCF) files."""

    def __init__(self, file_path: str, genome: str = "hg38", min_quality: float = 0.0):
        self.file_path = Path(file_path)
        self.genome = genome
        self.min_quality = min_quality
        self._header_lines: list[str] = []
        self._sample_names: list[str] = []
        self._metadata: Dict[str, Any] = {}

    def load(self) -> list[VariantRecord]:
        """Load all variants from the VCF file."""
        if not self.file_path.exists():
            raise FileNotFoundError(f"VCF file not found: {self.file_path}")

        variants: list[VariantRecord] = []
        with open(self.file_path, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith("##"):
                    self._parse_meta(line)
                elif line.startswith("#"):
                    self._parse_header(line)
                else:
                    variant = self._parse_variant(line)
                    if variant and variant.qual >= self.min_quality:
                        variants.append(variant)

        return variants

    def load_region(self, chrom: str, start: int, end: int) -> list[VariantRecord]:
        """Load variants within a specific genomic region."""
        all_variants = self.load()
        return [
            v for v in all_variants
            if v.chrom == chrom and start <= v.pos <= end
        ]

    def get_sample_names(self) -> list[str]:
        """Return the sample names from the VCF header."""
        return self._sample_names

    def get_metadata(self) -> Dict[str, Any]:
        """Return VCF metadata."""
        return self._metadata

    def _parse_meta(self, line: str):
        """Parse a VCF metadata line (##key=value)."""
        line = line[2:]  # Strip '##'
        if "=" in line:
            key, value = line.split("=", 1)
            if key not in self._metadata:
                self._metadata[key] = []
            self._metadata[key].append(value)

    def _parse_header(self, line: str):
        """Parse the VCF header line (#CHROM ...)."""
        fields = line[1:].strip().split("\t")
        if len(fields) > 9:
            self._sample_names = fields[9:]

    def _parse_variant(self, line: str) -> Optional[VariantRecord]:
        """Parse a single VCF variant line."""
        fields = line.split("\t")
        if len(fields) < 8:
            return None

        chrom = fields[0]
        pos = int(fields[1])
        vid = fields[2]
        ref = fields[3]
        alt = fields[4]
        qual = float(fields[5]) if fields[5] not in (".", "") else 0.0
        filter_status = fields[6]
        info_str = fields[7]

        # Parse INFO field
        info = self._parse_info(info_str)

        # Parse genotype if available
        genotype = None
        if len(fields) > 9:
            fmt = fields[8].split(":")
            sample_data = fields[9].split(":")
            if "GT" in fmt:
                gt_idx = fmt.index("GT")
                genotype = sample_data[gt_idx] if gt_idx < len(sample_data) else None

        return VariantRecord(
            chrom=chrom,
            pos=pos,
            id=vid,
            ref=ref,
            alt=alt,
            qual=qual,
            filter_status=filter_status,
            info=info,
            genotype=genotype,
        )

    @staticmethod
    def _parse_info(info_str: str) -> Dict[str, Any]:
        """Parse the INFO field (semicolon-separated key=value pairs)."""
        info: Dict[str, Any] = {}
        for item in info_str.split(";"):
            if not item:
                continue
            if "=" in item:
                key, value = item.split("=", 1)
                # Try to convert numeric values
                try:
                    info[key] = int(value)
                except ValueError:
                    try:
                        info[key] = float(value)
                    except ValueError:
                        info[key] = value
            else:
                info[item] = True  # Flag fields
        return info
