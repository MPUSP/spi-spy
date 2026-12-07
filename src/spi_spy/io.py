from __future__ import annotations

from io import StringIO
from pathlib import Path

from BCBio import GFF
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from .models import Feature


def read_fasta(path: str) -> dict[str, str]:
    records: dict[str, str] = {}
    for record in SeqIO.parse(path, "fasta"):
        records[record.id] = str(record.seq).upper()
    if not records:
        raise ValueError("FASTA contains no sequences")
    return records


def read_gff(path: str) -> tuple[list[Feature], dict[str, bool]]:
    features: list[Feature] = []
    circular: dict[str, bool] = {}

    with open(path, "r") as gff_file:
        default_sources = [
            {"RefSeq": tp}
            for tp in [
                "tRNA",
                "CDS",
                "tmRNA",
                "ncRNA",
                "pseudogene",
                "region",
            ]
        ]
        gff_source_type = []
        for i in default_sources:
            gff_source_type += list(i.items())
        limits = {"gff_source_type": gff_source_type}
        for rec in GFF.parse(gff_file, limit_info=limits):
            for feat in rec.features:
                if feat.type == "region":
                    circular[rec.id] = (
                        feat.qualifiers.get("Is_circular", "")[0].lower() == "true"
                    )
                    continue

                features.append(
                    Feature(
                        contig=rec.id,
                        start=int(feat.location.start),
                        end=int(feat.location.end),
                        strand="+" if feat.location.strand == 1 else "-",
                        feature_type=feat.type,
                        name=feat.qualifiers.get("gene", [""])[0],
                        locus_tag=feat.qualifiers.get("locus_tag", [""])[0],
                        product=feat.qualifiers.get("product", [""])[0] or "",
                    )
                )
        return features, circular


def write_gff(result, path=None) -> str:
    contigs: dict[str, list] = {}
    for candidate in result.candidates:
        if candidate.contig not in contigs:
            contigs[candidate.contig] = []
        contigs[candidate.contig].append(candidate)

    records = []
    for contig_id, candidates in sorted(contigs.items()):
        # Create a SeqRecord for this contig (without sequence data)
        rec = SeqRecord(seq=Seq(""), id=contig_id, description="")

        # Create features from candidates
        features = []
        for candidate in sorted(candidates, key=lambda c: c.start):
            # Convert strand representation: '+' or '-' to 1 or -1
            strand = 1 if candidate.strand == "+" else -1

            # Build qualifiers with candidate information
            qualifiers: dict[str, bool] = {}
            for key, value in candidate.as_dict().items():
                if key == "candidate_id":
                    qualifiers["ID"] = value
                    qualifiers["Name"] = value
                else:
                    qualifiers[key] = value

            # Create the feature
            feature = SeqFeature(
                FeatureLocation(candidate.start, candidate.end, strand=strand),
                type="SPI_candidate",
                qualifiers=qualifiers,
            )
            features.append(feature)

        rec.features = features
        records.append(rec)

    # Write to file or string
    if path is not None:
        path = Path(path).expanduser().resolve()
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8") as handle:
            GFF.write(records, handle)
        return str(path)
    else:
        # Write to string buffer
        output = StringIO()
        GFF.write(records, output)
        return output.getvalue()
