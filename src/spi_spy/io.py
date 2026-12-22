from __future__ import annotations

import re
from pathlib import Path
from urllib.parse import quote

import pyranges1 as pr
from Bio import SeqIO

from .models import Feature, ScanResult


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    for record in SeqIO.parse(path, "fasta"):
        stripped_id = re.sub("^[a-z]+\\|", "", record.id)
        records[stripped_id] = str(record.seq).upper()
    if not records:
        raise ValueError("FASTA contains no sequences")
    return records


def read_gff(
    path: Path, gff_sources: list[str], gff_features: list[str]
) -> tuple[list[Feature], dict[str, bool]]:
    features: list[Feature] = []
    circular: dict[str, bool] = {}

    # import gff as pyranges1 object
    gff = pr.read_gff3(path)

    # filter only relevant source Feature types
    gff_filtered = gff[
        (gff.Source.isin(gff_sources)) & (gff.Feature.isin(gff_features))
    ]

    for _, row in gff_filtered.iterrows():
        if row.Feature == "region":
            circular[row["Chromosome"]] = row["Is_circular"].lower() == "true"
            continue
        if row.Feature in ["CDS", "tmRNA", "ncRNA", "tRNA"]:
            gene_name = (
                row.gene if row.gene and type(row.gene) is str else row.locus_tag
            )
        else:
            gene_name = row.Name if row.Name and type(row.Name) is str else row.ID

        features.append(
            Feature(
                contig=row.Chromosome,
                start=int(row.Start),
                end=int(row.End),
                strand=row.Strand,
                feature_type=row.Feature,
                name=gene_name,
                locus_tag=row.locus_tag,
                product=(
                    row.get("product", "")
                    if type(row.get("product", "")) is str
                    else ""
                ),
            )
        )
    return features, circular


def write_gff(result: ScanResult, path: Path | None = None) -> str:
    rows = []
    for candidate in sorted(result.candidates, key=lambda c: (c.contig, c.start)):
        values = candidate.as_dict()
        attributes = {"ID": values.pop("candidate_id"), "Name": candidate.candidate_id}
        values.pop("source")
        values.pop("score")
        attributes.update(sorted(values.items()))

        # PyRanges does not escape GFF3 attribute values itself.
        encoded = []
        for key, value in attributes.items():
            items = value if isinstance(value, tuple) else (value,)
            encoded.append(
                f"{key}=" + ",".join(quote(str(item), safe=": /") for item in items)
            )
        rows.append(
            {
                "Chromosome": candidate.contig,
                "Start": candidate.start - 1,
                "End": candidate.end,
                "Source": candidate.source,
                "Feature": "SPI_candidate",
                "Score": candidate.score,
                "Strand": candidate.strand,
                "Attributes": ";".join(encoded),
            }
        )

    text = "##gff-version 3\n"
    if rows:
        body = pr.PyRanges(rows).to_gff3(map_cols={"attribute": "Attributes"})
        if body is None:
            raise RuntimeError("PyRanges did not return GFF3 text")
        text += body

    if path is not None:
        path = Path(path).expanduser().resolve()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return str(path)
    return text
