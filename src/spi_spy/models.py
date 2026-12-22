from dataclasses import asdict, dataclass
from re import sub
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
    insertion_sites: dict[str, list[str]]
    length_min: int | float | None
    length_max: int | float | None
    gc_min: float | None
    gc_max: float | None
    proteins: list[list[str]]
    species: str = ""
    subspecies: str = ""
    serovars: str = ""
    source_text: str = ""


@dataclass(frozen=True)
class HmmMatch:
    family: str
    score: float
    evalue: float
    coverage: float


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
    matched_genes: tuple[str, ...]
    unmatched_reference_genes: tuple[str, ...]
    gene_match_count: int
    reference_gene_count: int
    gene_recall: float
    gene_precision: float
    source: str = "rule"

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class ScanResult:
    candidates: tuple[Candidate, ...]
    alternative: tuple[Candidate, ...]
    parameters: dict[str, Any]

    def as_dict(self) -> dict[str, Any]:
        return {
            "candidates": [candidate.as_dict() for candidate in self.candidates],
            "alternative": [candidate.as_dict() for candidate in self.alternative],
            "parameters": self.parameters,
        }


def normalize_name(value: str) -> str:
    value = sub(r"\([^)]*\)", " ", value.lower())
    return sub(r"[^a-z0-9]+", "", value)
