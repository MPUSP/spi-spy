from dataclasses import asdict, dataclass, field
from typing import Any


@dataclass(frozen=True)
class Feature:
    contig: str
    start: int
    end: int
    strand: str = "+"
    feature_type: str = "CDS"
    name: str = ""
    locus_tag: str = ""
    product: str = ""


@dataclass(frozen=True)
class SPIProfile:
    spi: str
    insertion_sites: tuple[str, ...]
    length_min: int | float | None
    length_max: int | float | None
    gc_min: float | None
    gc_max: float | None
    proteins: tuple[str, ...]
    homologs: tuple[str, ...]
    species: str = ""
    subspecies: str = ""
    serovars: str = ""
    source_text: str = ""


@dataclass(frozen=True)
class Candidate:
    candidate_id: str
    spi: str
    confidence: str
    score: float
    contig: str
    start: int
    end: int
    strand: str
    length: int
    gc_percent: float
    flanking_gc_percent: float
    gc_delta: float
    length_ratio: float | None
    insertion_site_matches: tuple[str, ...]
    flanking_trna_matches: tuple[str, ...]
    matched_genes: tuple[str, ...]
    unmatched_reference_genes: tuple[str, ...]
    gene_match_count: int
    reference_gene_count: int
    gene_recall: float
    gene_precision: float
    rule_evidence: dict[str, float] = field(default_factory=dict)
    source: str = "rule"

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class ScanResult:
    candidates: tuple[Candidate, ...]
    parameters: dict[str, Any]
    warnings: tuple[str, ...] = ()

    def as_dict(self) -> dict[str, Any]:
        return {
            "candidates": [candidate.as_dict() for candidate in self.candidates],
            "parameters": self.parameters,
            "warnings": list(self.warnings),
        }


def normalize_name(value: str) -> str:
    import re

    value = re.sub(r"\([^)]*\)", " ", value.lower())
    return re.sub(r"[^a-z0-9]+", "", value)
