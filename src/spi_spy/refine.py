import pyranges1 as pr

from .models import Candidate


def deduplicate_candidates(
    candidates: list[Candidate],
) -> tuple[list[Candidate], list[Candidate]]:
    if not candidates:
        return [], []

    best: list[Candidate] = []
    alternative: list[Candidate] = []

    for spi in {candidate.spi for candidate in candidates}:
        spi_candidates = [c for c in candidates if c.spi == spi]
        if len(spi_candidates) <= 1:
            best.append(spi_candidates[0])
            continue
        intervals = pr.PyRanges(
            {
                "Chromosome": [cd.contig for cd in spi_candidates],
                "Start": [cd.start - 1 for cd in spi_candidates],
                "End": [cd.end for cd in spi_candidates],
                "CandidateIndex": list(range(len(spi_candidates))),
            }
        )

        # find overlapping candidates
        overlaps = intervals.join_overlaps(
            intervals, strand_behavior="ignore", report_overlap_column="Overlap"
        )

        # remove self-overlaps
        overlaps = overlaps[overlaps["CandidateIndex"] != overlaps["CandidateIndex_b"]]
        # keep only candidates with at least X fraction overlap
        threshold = 0.5
        fraction_overlap = overlaps["Overlap"] / (overlaps["End"] - overlaps["Start"])
        overlaps = overlaps[fraction_overlap >= threshold]

        # create groups of neighboring/overlapping candidates
        neighbors: list[set[int]] = [set() for _ in spi_candidates]
        for left, right in zip(
            overlaps["CandidateIndex"], overlaps["CandidateIndex_b"]
        ):
            if left != right:
                neighbors[left].add(right)

        # rank candidates based on gene match count, score,
        # length, and start position as tie breaker, in that order
        best_index: set[int] = set()
        alternative_index: set[int] = set()
        for i, group in enumerate(neighbors):
            if not group:
                best_index.add(i)
                continue
            # keep only the best candidate in the group
            group.add(i)
            ranked = sorted(
                group,
                key=lambda j: (
                    -spi_candidates[j].gene_match_count,
                    -spi_candidates[j].score,
                    -(spi_candidates[j].end - spi_candidates[j].start),
                    spi_candidates[j].start,
                ),
            )
            best_index.add(ranked[0])
            alternative_index.update(ranked[1:])

        # collect best and alternative candidates based on the indices
        best.extend([spi_candidates[i] for i in best_index])
        alternative.extend(
            [spi_candidates[i] for i in alternative_index if i not in best_index]
        )

    return sorted(best, key=lambda c: (-c.score, c.spi)), sorted(
        alternative, key=lambda c: (-c.score, c.spi)
    )
