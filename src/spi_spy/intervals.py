from .models import Feature, HmmMatch, SPIProfile, normalize_name


def feature_matches(
    site: list[str],
    features: list[Feature],
    refmatches: dict[Feature, HmmMatch] | None = None,
) -> list[Feature]:
    matches: list[Feature] = []
    site_names = {normalize_name(name) for name in site}
    for feature in features:
        if refmatches is not None and feature in refmatches:
            fnames = {normalize_name(refmatches[feature].family)}
        else:
            fnames = {
                normalize_name(feature.name),
                normalize_name(feature.locus_tag),
                normalize_name(feature.product),
            }
        fnames.discard("")
        if fnames & site_names:
            matches.append(feature)
    return matches


def candidate_intervals(
    profile: SPIProfile,
    contig: str,
    sequence: str,
    features: list[Feature],
    length_tolerance: float,
    trna_matches: dict[Feature, HmmMatch] | None = None,
    protein_matches: dict[Feature, HmmMatch] | None = None,
) -> list[tuple[int, int, list[str]]]:

    refmatches = {**(trna_matches or {}), **(protein_matches or {})}
    site_features = [
        feature_matches(
            profile.insertion_sites[site],
            [feature for feature in features if feature.contig == contig],
            refmatches,
        )
        for site in ("site_1", "site_2")
    ]

    intervals: list[tuple[int, int, list[str]]] = []

    minimum = profile.length_min or 1000
    maximum = profile.length_max or minimum

    for first in site_features[0]:
        seconds = site_features[1]
        if not seconds:
            seconds = [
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

        for second in seconds:
            start = min(first.start, second.start)
            end = max(first.end, second.end)
            if not 0 <= start < end <= len(sequence):
                continue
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
            if refmatches is not None:
                for index, feature in enumerate((first, second)):
                    match = refmatches.get(feature)
                    site = profile.insertion_sites[f"site_{index + 1}"]
                    if match and normalize_name(match.family) in {
                        normalize_name(name) for name in site
                    }:
                        anchor_names[index] += (
                            f" [HMM:{match.family} score={match.score:.1f}"
                            f" E={match.evalue:.2g} coverage={match.coverage:.2f}]"
                        )
            intervals.append((start, end, anchor_names))

    return intervals
