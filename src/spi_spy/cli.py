from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import pandas as pd

from .io import write_gff
from .references import (
    load_bundled_profiles,
    load_bundled_references,
    load_profiles_from_disk,
    parse_profiles,
    save_profiles,
)
from .scanner import scan_genome


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="spi-spy",
        description="Rule-based screening for known Salmonella pathogenicity islands",
    )
    subcommands = parser.add_subparsers(dest="command", required=True)

    # Parse sub-command
    parse = subcommands.add_parser(
        "parse",
        help="""
        Parse reference tables and export profiles.
        This command is normally not required to be run by the user.
        It will attempt to (re-)import SPI reference tables published by
        Sia et al., 2025, https://www.sciencedirect.com/science/article/pii/S0966842X25000381.
        """,
    )
    parse.add_argument(
        "--reference-dir",
        type=Path,
        help="directory containing SPI CSV tables",
        default=Path("data/tables"),
    )
    parse.add_argument(
        "--output",
        type=Path,
        help="Output prefix to save parsed profiles (default: data/profiles/SPI-<number>.json)",
        default=Path("data/profiles/SPI-"),
    )

    # Scan sub-command
    scan = subcommands.add_parser(
        "scan",
        help="""
        Scan a FASTA genome for potential SPIs.
        This is the main command for SPI-Spy.
        It will analyze the genome sequence and annotation
        of the input genome to identify potential SPIs.
        """,
    )
    scan.add_argument(
        "--fasta", required=True, type=Path, help="genome sequence in FASTA format"
    )
    scan.add_argument(
        "--gff", required=True, type=Path, help="genome annotation in GFF3/GFF format"
    )
    scan.add_argument(
        "--sources",
        nargs="+",
        default=["RefSeq", "GenBank"],
        type=str,
        help="Only entries with these source types are imported from the GFF, by default RefSeq and GenBank",
    )
    scan.add_argument(
        "--features",
        nargs="+",
        default=["CDS", "tRNA", "tmRNA", "ncRNA", "pseudogene", "region"],
        type=str,
        help="Only entries with these feature types are imported from the GFF, by default CDS, tRNA, tmRNA, ncRNA, pseudogene and region",
    )
    scan.add_argument(
        "--profiles",
        type=Path,
        help="path to directory with parsed profiles (default: bundled profiles)",
    )
    scan.add_argument(
        "--trna-reference",
        type=Path,
        help="build tRNA family HMMs from this reference FASTA for sequence matching",
    )
    scan.add_argument(
        "--protein-reference",
        type=Path,
        help="build protein family HMMs from this reference FASTA for sequence matching",
    )
    scan.add_argument(
        "--output",
        type=Path,
        help="Output prefix for TSV, JSON or GFF files",
    )
    scan.add_argument(
        "--format",
        choices=["tsv", "json", "gff"],
        nargs="+",
        default=["tsv", "json", "gff"],
        type=str,
        help="Output format(s) for the scan results",
    )
    scan.add_argument(
        "--top",
        type=int,
        help="number of top candidates to report, by default all candidates are reported",
        default=None,
    )
    scan.add_argument(
        "--neighbor-window",
        type=int,
        default=5000,
        help="length of flanking regions for GC calculation",
    )
    scan.add_argument(
        "--length-tolerance",
        type=float,
        default=0.20,
        help="tolerance for profile's minimum and maximum lengths",
    )
    scan.add_argument(
        "--minimum-confidence",
        choices=("insufficient", "weak", "moderate", "strong"),
        type=str,
        default="weak",
        help="minimum confidence level for reported candidates",
    )
    scan.add_argument(
        "--include-fasta-only",
        action="store_true",
        default=False,
        help="include candidates based only on FASTA sequence, ignoring GFF annotation; CURRENTLY NOT IMPLEMENTED!",
    )
    scan.add_argument(
        "--plot",
        action="store_true",
        help="save an interactive HTML plot for each candidate (requires --output and --gff)",
    )
    return parser


def candidate_dataframe(result) -> pd.DataFrame:
    fields = [
        "candidate_id",
        "spi",
        "confidence",
        "score",
        "contig",
        "start",
        "end",
        "length",
        "gc_percent",
        "flanking_gc_percent",
        "gc_delta",
        "length_ratio",
        "insertion_site_matches",
        "gene_match_count",
        "reference_gene_count",
        "gene_recall",
        "gene_precision",
        "matched_genes",
        "unmatched_reference_genes",
    ]
    rows: list[dict] = []
    for candidate in result.candidates:
        row = candidate.as_dict()
        row["insertion_site_matches"] = ";".join(candidate.insertion_site_matches)
        row["matched_genes"] = ";".join(candidate.matched_genes)
        row["unmatched_reference_genes"] = ";".join(candidate.unmatched_reference_genes)
        rows.append({field: row[field] for field in fields})
    return pd.DataFrame(rows, columns=fields)


def write_tsv(result, path: Path | None = None) -> str:
    frame = candidate_dataframe(result)
    if path is not None:
        frame.to_csv(path, sep="\t", index=False)
        return str(path)
    else:
        # return the TSV content as a string
        return frame.to_csv(sep="\t", index=False)


def main(argv: list[str] | None = None) -> int:
    # logger setup
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s - %(message)s"
    )
    logger = logging.getLogger(__name__)

    parser = build_parser()
    args = parser.parse_args(argv)
    if (
        args.command == "scan"
        and args.plot
        and (args.output is None or args.gff is None)
    ):
        parser.error("--plot requires both --output and --gff")

    if args.command == "parse":
        try:
            profiles = parse_profiles(args.reference_dir.expanduser().resolve())
            logger.info(f"Parsed SPI profiles from {args.reference_dir}.")
            save_profiles(profiles, args.output.expanduser().resolve())
            logger.info(f"Saved parsed profiles in JSON format to {args.output}.")
            return 0
        except (OSError, ValueError) as error:
            logger.error(str(error))
            return 2

    elif args.command == "scan":
        try:
            if args.profiles is None:
                profiles = load_bundled_profiles()
                logger.info("Loaded bundled SPI profiles.")
            else:
                profiles = load_profiles_from_disk(args.profiles.expanduser().resolve())
                logger.info(f"Loaded profiles from {args.profiles}.")

            if args.trna_reference is None:
                trna_reference = load_bundled_references(reftype="trnas")
                logger.info("Loaded bundled tRNA references.")
            else:
                trna_reference = Path(args.trna_reference)
                logger.info(f"Loaded tRNA reference from {args.trna_reference}.")

            if args.protein_reference is None:
                protein_reference = load_bundled_references(reftype="proteins")
                logger.info("Loaded bundled protein references.")
            else:
                protein_reference = Path(args.protein_reference)
                logger.info(f"Loaded protein reference from {args.protein_reference}.")

            result = scan_genome(
                profiles=profiles,
                fasta=args.fasta.expanduser().resolve(),
                gff=args.gff.expanduser().resolve(),
                gff_sources=args.sources,
                gff_features=args.features,
                neighbor_window=args.neighbor_window,
                length_tolerance=args.length_tolerance,
                minimum_confidence=args.minimum_confidence,
                top=args.top,
                trna_reference=trna_reference,
                protein_reference=protein_reference,
            )
            logger.info(f"Scan completed for genome {args.fasta}.")
            logger.info(f"Detected {len(result.candidates)} SPI candidate(s):")
            for candidate in result.candidates:
                logger.info(
                    f"  {candidate.candidate_id} ({candidate.spi}) - "
                    f"{candidate.confidence} confidence, score={candidate.score:.2f}"
                )
            if result.alternative:
                logger.info(
                    f"A total of {len(result.alternative)} alternative SPI candidate(s) were removed as they exceed the overlap threshold:"
                )
                for candidate in result.alternative:
                    logger.info(
                        f"  {candidate.candidate_id} ({candidate.spi}) - "
                        f"{candidate.confidence} confidence, score={candidate.score:.2f}"
                    )
            if args.output is None:
                output_prefix = Path("-")
                logger.info(
                    "No output prefix specified, exporting scan results to standard output (STDOUT)."
                )
            else:
                output_prefix = args.output.expanduser().resolve()
                output_prefix.parent.mkdir(parents=True, exist_ok=True)

            if args.plot:
                from .plotting import plot_candidates

                for path in plot_candidates(
                    result.candidates,
                    args.gff.expanduser().resolve(),
                    args.fasta.expanduser().resolve(),
                    output_prefix,
                ):
                    logger.info(f"Saved candidate plot to {path}.")

            if not any(fmt in args.format for fmt in ("json", "tsv", "gff")):
                logger.error(f"Unsupported format: {args.format}")
                return 2

            if "json" in args.format:
                text = json.dumps(result.as_dict(), indent=2, sort_keys=True)
                if args.output:
                    output_path = output_prefix.with_suffix(".json")
                    with output_path.open("w", encoding="utf-8") as handle:
                        handle.write(text + "\n")
                    logger.info(f"Saved scan results in JSON format to {output_path}.")
                else:
                    sys.stdout.write(text + "\n")

            if "tsv" in args.format:
                if args.output:
                    output_path = output_prefix.with_suffix(".tsv")
                    text = write_tsv(result, output_path)
                    logger.info(f"Saved scan results in TSV format to {output_path}.")
                else:
                    text = write_tsv(result, None)
                    sys.stdout.write(text)

            if "gff" in args.format:
                if args.output:
                    output_path = output_prefix.with_suffix(".gff")
                    text = write_gff(result, output_path)
                    logger.info(f"Saved scan results in GFF format to {output_path}.")
                else:
                    text = write_gff(result, None)
                    sys.stdout.write(text)

            return 0

        except (OSError, ValueError) as error:
            logger.error(str(error))
            return 2

    else:
        logger.error("a subcommand is required")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
