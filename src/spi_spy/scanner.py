from __future__ import annotations

from .io import read_fasta, read_gff
from .models import Candidate, Feature, ScanResult, SPIProfile, normalize_name


def gc_percent(sequence: str) -> float:
    usable = sum(base in "ACGT" for base in sequence.upper())
    if usable == 0:
        return 0.0
    gc = sum(base in "GC" for base in sequence.upper())
    return 100.0 * gc / usable


def _gc_prefix(sequence: str) -> tuple[list[int], list[int]]:
    gc_prefix = [0]
    acgt_prefix = [0]
    for base in sequence.upper():
        gc_prefix.append(gc_prefix[-1] + (1 if base in "GC" else 0))
        acgt_prefix.append(acgt_prefix[-1] + (1 if base in "ACGT" else 0))
    return gc_prefix, acgt_prefix


def _gc_from_prefix(prefix: tuple[list[int], list[int]], start: int, end: int) -> float:
    gc_prefix, acgt_prefix = prefix
    gc = gc_prefix[end] - gc_prefix[start]
    acgt = acgt_prefix[end] - acgt_prefix[start]
    if acgt == 0:
        return 0.0
    return 100.0 * gc / acgt


def _neighbor_gc_from_prefix(
    prefix: tuple[list[int], list[int]],
    start: int,
    end: int,
    length: int,
    sequence_length: int,
) -> float:
    left = max(0, start - length)
    right = min(sequence_length, end + length)
    gc_prefix, acgt_prefix = prefix
    gc = (gc_prefix[start] - gc_prefix[left]) + (gc_prefix[right] - gc_prefix[end])
    acgt = (acgt_prefix[start] - acgt_prefix[left]) + (
        acgt_prefix[right] - acgt_prefix[end]
    )
    return 100.0 * gc / acgt if acgt else 0.0


def _nearest_neighbor_gc(sequence: str, start: int, end: int, window: int) -> float:
    left = max(0, start - window)
    right = min(len(sequence), end + window)
    region = sequence[left:start] + sequence[end:right]
    return gc_percent(region)


def _feature_matches(
    profile: SPIProfile, features: list[Feature]
) -> tuple[list[Feature], list[str]]:
    aliases = {normalize_name(alias) for alias in profile.insertion_sites}
    matches: list[Feature] = []
    trna: list[str] = []
    for feature in features:
        names = {normalize_name(feature.name), normalize_name(feature.locus_tag)}
        names.discard("")
        if names & aliases:
            matches.append(feature)
            if feature.feature_type == "tRNA" or feature.name.lower().endswith(
                ("U", "X", "V", "T", "W")
            ):
                trna.append(feature.name or feature.locus_tag)
    return matches, trna


def _candidate_intervals(
    profile: SPIProfile,
    contig: str,
    sequence: str,
    features: list[Feature],
    include_fasta_only: bool,
    length_tolerance: float,
) -> list[tuple[int, int, list[str], list[str]]]:
    anchors, trnas = _feature_matches(
        profile, [f for f in features if f.contig == contig]
    )
    intervals: list[tuple[int, int, list[str], list[str]]] = []
    minimum = profile.length_min or 1000
    maximum = profile.length_max or minimum
    anchor_names = [feature.name or feature.locus_tag for feature in anchors]

    for anchor in anchors:
        anchor_start = anchor.start - 1
        for length in {minimum, (minimum + maximum) // 2, maximum}:
            start = max(0, anchor_start - length // 2)
            end = min(len(sequence), start + length)
            if end - start < length:
                start = max(0, end - length)
                end = min(len(sequence), start + length)
            intervals.append((int(start), int(end), anchor_names, trnas))

    if len(anchors) >= 2:
        ordered = sorted(anchors, key=lambda feature: feature.start)
        start = max(0, ordered[0].start - 1)
        end = min(len(sequence), ordered[-1].end)
        if (
            minimum * (1 - length_tolerance)
            <= end - start
            <= maximum * (1 + length_tolerance)
        ):
            intervals.append((int(start), int(end), anchor_names, trnas))

    if include_fasta_only:
        for length in {minimum, (minimum + maximum) // 2, maximum}:
            stride = max(1000, length // 4)
            for center in range(
                int(length // 2), int(len(sequence) - length // 2), int(stride)
            ):
                intervals.append(
                    (int(center - length // 2), int(center + length // 2), [], [])
                )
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
    gff: str | None = None,
    gc_window: int = 100,
    neighbor_window: int = 5000,
    length_tolerance: float = 0.20,
    minimum_confidence: str = "weak",
    include_fasta_only: bool = False,
    top: int | None = None,
) -> ScanResult:
    if minimum_confidence not in {"insufficient", "weak", "moderate", "strong"}:
        raise ValueError(
            "minimum_confidence must be insufficient, weak, moderate, or strong"
        )

    records = read_fasta(fasta)
    features: list[Feature] = []
    if gff:
        features, _ = read_gff(gff)
    warnings: list[str] = []
    if gff is None:
        warnings.append(
            "GFF not supplied: integration-site and protein evidence unavailable"
        )
        include_fasta_only = True

    candidates: list[Candidate] = []
    confidence_rank = {"insufficient": 0, "weak": 1, "moderate": 2, "strong": 3}
    for contig, sequence in records.items():
        gc_prefix = _gc_prefix(sequence)
        for profile in profiles:
            intervals = _candidate_intervals(
                profile,
                contig,
                sequence,
                features,
                include_fasta_only,
                length_tolerance,
            )
            for start, end, anchor_names, trna_names in intervals:
                length = end - start
                candidate_gc = _gc_from_prefix(gc_prefix, start, end)
                neighbor_gc = _neighbor_gc_from_prefix(
                    gc_prefix,
                    start,
                    end,
                    neighbor_window,
                    len(sequence),
                )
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
                        evidence["S2 protein recall >= 50%"] = 25.0
                        score += 25.0
                    elif protein_recall > 0:
                        evidence["partial S2 protein match"] = 10.0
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
                    flanking_trna_matches=tuple(trna_names),
                    matched_genes=tuple(matched_genes),
                    unmatched_reference_genes=tuple(unmatched_genes),
                    gene_match_count=len(matched_genes),
                    reference_gene_count=reference_count,
                    gene_recall=round(gene_recall, 3),
                    gene_precision=round(gene_precision, 3),
                    rule_evidence=evidence,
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
            "gc_window": gc_window,
            "neighbor_window": neighbor_window,
            "length_tolerance": length_tolerance,
            "minimum_confidence": minimum_confidence,
            "include_fasta_only": include_fasta_only,
        },
        warnings=tuple(warnings),
    )
