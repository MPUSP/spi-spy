from __future__ import annotations

import logging

from .io import read_fasta, read_gff
from .models import Candidate, Feature, ScanResult, SPIProfile, normalize_name


def gc_percent(sequence: str, start: int = 0, end: int | None = None) -> float:
    if end is None:
        end = len(sequence)
    subseq = sequence[start:end]
    gc = (subseq.count("C") + subseq.count("G")) / len(subseq) if subseq else 0.0
    return 100.0 * gc


def _feature_matches(site: list[str], features: list[Feature]) -> list[Feature]:
    matches: list[Feature] = []
    site_names = {normalize_name(name) for name in site}
    for feature in features:
        fnames = {normalize_name(feature.name), normalize_name(feature.locus_tag)}
        fnames.discard("")
        if fnames & site_names:
            matches.append(feature)
    return matches


def _candidate_intervals(
    profile: SPIProfile,
    contig: str,
    sequence: str,
    features: list[Feature],
    length_tolerance: float,
) -> list[tuple[int, int, list[str]]]:

    site_features = [
        _feature_matches(
            profile.insertion_sites[site],
            [feature for feature in features if feature.contig == contig],
        )
        for site in ("site_1", "site_2")
    ]

    intervals: list[tuple[int, int, list[str]]] = []

    minimum = profile.length_min or 1000
    maximum = profile.length_max or minimum

    for first in site_features[0]:
        if not site_features[1]:
            site_features[1] = [
                Feature(
                    contig=contig,
                    start=int(first.end + maximum),
                    end=int(first.end + maximum + 1),
                    name="custom-downstream-anchor",
                ),
                Feature(
                    contig=contig,
                    start=int(first.start - maximum - 1),
                    end=int(first.start - maximum),
                    name="custom-upstream-anchor",
                ),
            ]

        for second in site_features[1]:
            start = min(first.start, second.start)
            end = max(first.end, second.end)
            if not (
                minimum * (1 - length_tolerance)
                <= end - start
                <= maximum * (1 + length_tolerance)
            ):
                continue
            anchor_names = [
                first.name or first.locus_tag,
                second.name or second.locus_tag,
            ]
            intervals.append((start, end, anchor_names))

    return intervals


def _enclosed_features(
    features: list[Feature], contig: str, start: int, end: int
) -> list[Feature]:
    return [
        feature
        for feature in features
        if feature.contig == contig
        and feature.feature_type
        in [
            "CDS",
            "pseudogene",
            "tmRNA",
            "ncRNA",
        ]
        and feature.start - 1 <= end
        and feature.end >= start
    ]


def _protein_matches(
    profile: SPIProfile, features: list[Feature]
) -> tuple[list[str], list[str]]:
    references = list(dict.fromkeys(profile.proteins + profile.homologs))
    feature_names: set[str] = set()
    for feature in features:
        for value in (feature.name, feature.locus_tag, feature.product):
            normalized = normalize_name(value)
            if normalized:
                feature_names.add(normalized)

    matched: list[str] = []
    unmatched: list[str] = []
    for reference in references:
        reference_name = normalize_name(reference)
        if reference_name and any(
            reference_name == name
            or (
                len(reference_name) >= 4
                and (reference_name in name or name in reference_name)
            )
            for name in feature_names
        ):
            matched.append(reference)
        else:
            unmatched.append(reference)
    return matched, unmatched


def _deduplicate_candidates(candidates: list[Candidate]) -> list[Candidate]:
    best: dict[tuple[str, str, int, int], Candidate] = {}
    for candidate in candidates:
        key = (candidate.spi, candidate.contig, candidate.start, candidate.end)
        if key not in best or candidate.score > best[key].score:
            best[key] = candidate
    return sorted(best.values(), key=lambda c: (-c.score, c.spi, c.contig, c.start))


def scan_genome(
    profiles: list[SPIProfile],
    fasta: str,
    gff: str,
    neighbor_window: int = 5000,
    length_tolerance: float = 0.20,
    minimum_confidence: str = "weak",
    top: int | None = None,
) -> ScanResult:

    # logger setup
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s - %(message)s"
    )
    logger = logging.getLogger(__name__)

    if minimum_confidence not in {"insufficient", "weak", "moderate", "strong"}:
        raise ValueError(
            "minimum_confidence must be insufficient, weak, moderate, or strong"
        )

    records = read_fasta(fasta)
    logger.info(f"Parsed {len(records)} contigs from FASTA.")

    features, circular = read_gff(gff)
    logger.info(
        f"Parsed {len(features)} features from {len(circular)} regions from GFF."
    )

    circular_contigs = {k for k, v in circular.items() if v}
    if circular_contigs:
        logger.info(f"Circular contigs: {circular_contigs}")

    candidates: list[Candidate] = []
    confidence_rank = {"insufficient": 0, "weak": 1, "moderate": 2, "strong": 3}

    for contig, sequence in records.items():
        for profile in profiles:
            intervals = _candidate_intervals(
                profile,
                contig,
                sequence,
                features,
                length_tolerance,
            )
            for start, end, anchor_names in intervals:
                length = end - start
                candidate_gc = gc_percent(sequence, start, end)
                neighbor_gc = (
                    gc_percent(sequence, start - neighbor_window, start)
                    + gc_percent(sequence, end, end + neighbor_window)
                ) / 2
                gc_delta = candidate_gc - neighbor_gc

                mid_length = None
                if profile.length_min is not None and profile.length_max is not None:
                    mid_length = (profile.length_min + profile.length_max) / 2
                length_ratio = length / mid_length if mid_length else None

                enclosed = _enclosed_features(features, contig, start, end)
                matched_genes, unmatched_genes = _protein_matches(profile, enclosed)
                reference_count = len(set(profile.proteins + profile.homologs))
                gene_recall = (
                    len(matched_genes) / reference_count if reference_count else 0.0
                )
                gene_precision = len(matched_genes) / max(
                    1, len(matched_genes) + len(enclosed)
                )

                evidence: dict[str, float] = {}
                score = 0.0
                if len(anchor_names) >= 2:
                    evidence["two insertion/flanking anchors"] = 35.0
                    score += 35.0
                elif len(anchor_names) == 1:
                    evidence["one insertion/flanking anchor"] = 20.0
                    score += 20.0
                if profile.length_min is not None and profile.length_max is not None:
                    if profile.length_min <= length <= profile.length_max:
                        evidence["length in profile range"] = 15.0
                        score += 15.0
                    elif (
                        profile.length_min * (1 - length_tolerance)
                        <= length
                        <= profile.length_max * (1 + length_tolerance)
                    ):
                        evidence["length near profile range"] = 7.0
                        score += 7.0
                if (
                    profile.gc_min is not None
                    and profile.gc_max is not None
                    and profile.gc_min <= candidate_gc <= profile.gc_max
                ):
                    evidence["GC in profile range"] = 15.0
                    score += 15.0
                if abs(gc_delta) >= 2.0:
                    evidence["GC differs from neighboring region"] = 8.0
                    score += 8.0
                if reference_count:
                    protein_recall = len(matched_genes) / reference_count
                    if protein_recall >= 0.5:
                        evidence["protein recall >= 50%"] = 25.0
                        score += 25.0
                    elif protein_recall > 0:
                        evidence["partial protein match"] = 10.0
                        score += 10.0

                if score >= 55 and (anchor_names or gene_recall >= 0.5):
                    confidence = "strong"
                elif score >= 35:
                    confidence = "moderate"
                elif anchor_names or gene_recall > 0:
                    confidence = "weak"
                else:
                    confidence = "insufficient"

                candidate = Candidate(
                    candidate_id=f"{profile.spi}:{contig}:{start + 1}-{end}",
                    spi=profile.spi,
                    confidence=confidence,
                    score=round(score, 2),
                    contig=contig,
                    start=start + 1,
                    end=end,
                    strand="+",
                    length=length,
                    gc_percent=round(candidate_gc, 2),
                    flanking_gc_percent=round(neighbor_gc, 2),
                    gc_delta=round(gc_delta, 2),
                    length_ratio=(
                        round(length_ratio, 3) if length_ratio is not None else None
                    ),
                    insertion_site_matches=tuple(anchor_names),
                    matched_genes=tuple(matched_genes),
                    unmatched_reference_genes=tuple(unmatched_genes),
                    gene_match_count=len(matched_genes),
                    reference_gene_count=reference_count,
                    gene_recall=round(gene_recall, 3),
                    gene_precision=round(gene_precision, 3),
                )
                if (
                    confidence_rank[candidate.confidence]
                    >= confidence_rank[minimum_confidence]
                ):
                    candidates.append(candidate)

    candidates = _deduplicate_candidates(candidates)
    if top is not None:
        candidates = candidates[:top]

    return ScanResult(
        candidates=tuple(candidates),
        parameters={
            "neighbor_window": neighbor_window,
            "length_tolerance": length_tolerance,
            "minimum_confidence": minimum_confidence,
        },
    )
