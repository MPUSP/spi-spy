from pathlib import Path

import pandas as pd
import pyranges1 as pr
import pyrangeyes as pe

from .models import Candidate

FLANK_SIZE = 2000


def plot_candidates(
    candidates: tuple[Candidate, ...], gff: Path, output_prefix: Path
) -> list[Path]:
    if not candidates:
        return []

    annotations = pr.read_gff3(gff)
    pe.set_engine("plotly")
    figures = []
    for index, candidate in enumerate(candidates, start=1):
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
        print(features)
        spi = pr.PyRanges(
            {
                "Chromosome": [candidate.contig],
                "Start": [max(0, candidate.start - 1)],
                "End": [candidate.end],
                "Strand": [candidate.strand],
                "Feature": ["SPI candidate"],
                "gene": [candidate.spi],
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
                fill_col="gene",
                colormap={candidate.spi: "green"},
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
        figure.update_layout(height=350)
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
