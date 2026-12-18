from .models import Feature, SPIProfile, normalize_name


def feature_matches(site: list[str], features: list[Feature]) -> list[Feature]:
    matches: list[Feature] = []
    site_names = {normalize_name(name) for name in site}
    for feature in features:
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
) -> list[tuple[int, int, list[str]]]:

    site_features = [
        feature_matches(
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
