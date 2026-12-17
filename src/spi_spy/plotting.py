from pathlib import Path

import Bio.SeqUtils
import pandas as pd
import plotly.graph_objects as go
import pyranges1 as pr
import pyrangeyes as pe
from matplotlib.axes import Axes

from .io import read_fasta
from .models import Candidate

FLANK_SIZE = 2000


def rgb_to_hex(r, g, b):
    return f"#{r:02X}{g:02X}{b:02X}"


def gc_over_window(
    sequence: str, window_size: int | None = None
) -> tuple[list[int], list[int], list[float], list[float]]:

    if window_size is None:
        window_size = max(1, len(sequence) // 100)
    gc_content = []
    starts = []
    ends = []
    for i in range(0, len(sequence), window_size):
        window = sequence[i : i + window_size]
        gc_count = window.count("G") + window.count("C")
        gc_content.append(gc_count / window_size)
        starts.append(int(i))
        ends.append(int(i + window_size))
    gc_skew = Bio.SeqUtils.GC_skew(sequence, window=window_size)
    assert len(gc_content) == len(gc_skew)
    return (starts, ends, gc_content, gc_skew)


def gc_scatterplot(
    gc: pr.PyRanges, colorscale: str = "Viridis", size: float = 1.5
) -> tuple[go.Scatter | Axes, dict[str, str]]:
    scatterplot = pe.make_scatter(gc, y="GC_content", engine="ply")
    scatter = scatterplot[0]
    assert isinstance(scatter, go.Scatter)
    scatter.update(
        marker={
            "color": gc["GC_content"].tolist(),
            "colorscale": colorscale,
            "size": size,
        }
    )
    annotation = scatterplot[1]
    annotation.update(title="")
    return scatterplot


def plot_candidates(
    candidates: tuple[Candidate, ...], gff: Path, fasta: Path, output_prefix: Path
) -> list[Path]:
    if not candidates:
        return []

    annotations = pr.read_gff3(gff)
    records = read_fasta(fasta)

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

    gc = pr.PyRanges()
    for contig, sequence in records.items():
        starts, ends, gc_content, gc_skew = gc_over_window(sequence, window_size=100)
        new_gc = pr.PyRanges(
            {
                "Chromosome": [contig] * len(starts),
                "Start": starts,
                "End": ends,
                "Strand": ["+"] * len(starts),
                "GC_content": gc_content,
                "GC_skew": gc_skew,
            }
        )
        gc = pr.concat([gc, new_gc])

    if len(gc) and len(pd.unique(all_spis.Chromosome)) == 1:
        aligned = gc_scatterplot(gc)
    else:
        aligned = (go.Scatter(), {})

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
        add_aligned_plots=[aligned] if len(aligned[1]) else None,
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
        # create 1 track for GC content if applicable
        gc_selection = gc[
            (gc.Chromosome == candidate.contig)
            & (gc.Start >= candidate.start - FLANK_SIZE)
            & (gc.End <= candidate.end + FLANK_SIZE)
        ]
        aligned = gc_scatterplot(gc_selection, size=2.5)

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
            add_aligned_plots=[aligned] if len(aligned[1]) else None,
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
