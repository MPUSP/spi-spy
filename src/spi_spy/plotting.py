from pathlib import Path

import pandas as pd
import pyranges1 as pr
import pyrangeyes as pe

from .models import Candidate

FLANK_SIZE = 2000


def rgb_to_hex(r, g, b):
    return f"#{r:02X}{g:02X}{b:02X}"


def plot_candidates(
    candidates: tuple[Candidate, ...], gff: Path, output_prefix: Path
) -> list[Path]:
    if not candidates:
        return []

    annotations = pr.read_gff3(gff)

    # set graphical plot options
    pe.set_engine("plotly")
    pe.set_options({"arrow_size": 0.005, "interval_height": 0.2, "track_bg": "#f0f0f0"})
    figures = []

    # create colormap for all the detected SPIs
    from matplotlib import colormaps

    tab20 = colormaps["tab20"]
    colors = [tab20(i)[:3] for i in range(tab20.N)]
    colormap = {
        candidate.spi: rgb_to_hex(*(int(c * 255) for c in colors[i % len(colors)]))
        for i, candidate in enumerate(candidates)
    }

    # draw overview plot of all SPIs
    all_spis = pr.PyRanges(
        {
            "Chromosome": [candidate.contig for candidate in candidates],
            "Start": [candidate.start for candidate in candidates],
            "End": [candidate.end for candidate in candidates],
            "Strand": [candidate.strand for candidate in candidates],
            "Label": [candidate.spi for candidate in candidates],
            "PlotID": ["candidate" for _ in candidates],
        }
    )
    overview = pe.plot(
        pe.Track(
            all_spis,
            name="All SPIs",
            outline_color="#333333",
            fill_col="Label",
            colormap=colormap,
        ),
        limits=(0, max(annotations.End)),
        label="{Label}",
        legend=True,
        return_plot="fig",
    )
    overview.update_layout(height=300)
    figures.append(overview)

    # draw individual candidate plots
    for _, candidate in enumerate(candidates, start=1):
        start = max(0, candidate.start - 1 - FLANK_SIZE)
        end = candidate.end + FLANK_SIZE
        features = annotations[
            (annotations["Chromosome"] == candidate.contig)
            & (annotations["Feature"].isin(["gene"]))
            & (annotations["Start"] <= end)
            & (annotations["End"] >= start)
        ]
        features["Label"] = (
            features["gene"]
            .replace("", pd.NA)
            .fillna(features["Name"].replace("", pd.NA))
            .fillna(features["locus_tag"].replace("", pd.NA))
            .fillna(features["Feature"])
        )
        features["PlotID"] = [f"feature-{i}" for i in range(len(features))]
        features["Function"] = [
            (
                "Virulence factor"
                if f["Name"].lower() in candidate.matched_genes
                else "Other"
            )
            for _, f in features.iterrows()
        ]
        spi = pr.PyRanges(
            {
                "Chromosome": [candidate.contig],
                "Start": [max(0, candidate.start - 1)],
                "End": [candidate.end],
                "Strand": [candidate.strand],
                "Feature": ["SPI candidate"],
                "gene": [""],
                "Name": [candidate.candidate_id],
                "locus_tag": [""],
                "product": [""],
                "Label": [candidate.spi],
                "PlotID": ["candidate"],
            }
        )

        # create 1 track for SPI and 1 for selected features
        tracks = [
            pe.Track(
                spi,
                name=f"SPI:\n{candidate.spi}",
                outline_color="#333333",
                fill_col="Label",
                colormap=colormap,
            )
        ]
        if not features.empty:
            tracks.append(
                pe.Track(
                    features,
                    name=f"Features\n({candidate.contig})",
                    outline_color="#333333",
                    fill_col="Function",
                    colormap={"Virulence factor": "red", "Other": "grey"},
                )
            )
        # set graphical plot options
        pe.set_options({"arrow_size": 0.005})

        # draw figure
        figure = pe.plot(
            tracks,
            id_col="PlotID",
            max_shown=max(1, len(features)),
            limits=(start, end),
            label="{Label}",
            tooltip="Type: {Feature}<br>Gene: {gene}<br>Locus: {locus_tag}",
            legend=True,
            return_plot="fig",
        )

        # export figure to HTML
        figure.update_layout(height=300)
        figures.append(figure)

    path = output_prefix.with_suffix(".plots.html")
    parts = [
        figure.to_html(full_html=False, include_plotlyjs=(i == 0))
        for i, figure in enumerate(figures)
    ]
    path.write_text(
        "<html><head><meta charset='utf-8'></head><body>"
        + "\n".join(parts)
        + "</body></html>",
        encoding="utf-8",
    )
    return [path]
