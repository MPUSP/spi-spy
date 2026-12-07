import json
from pathlib import Path

import pandas as pd
import pytest

from spi_spy.cli import main
from spi_spy.io import read_fasta, read_gff
from spi_spy.references import load_profiles, load_profiles_from_disk, save_profiles
from spi_spy.scanner import gc_percent, scan_genome

ROOT = Path(__file__).resolve().parents[1]
FASTA = ROOT / "data" / "genomes" / "genomic.fna"
GFF = ROOT / "data" / "genomes" / "genomic.gff"


def test_reference_tables_cover_24_spis():
    profiles = load_profiles(Path("data") / "tables")
    assert len(profiles) == 24
    assert {profile.spi for profile in profiles} == {
        f"SPI-{number}" for number in range(1, 25)
    }


def test_lt2_fasta_and_gff_parsing():
    records = read_fasta(str(FASTA))
    assert len(records) == 2
    sequence = records["NC_003197.2"]
    assert len(sequence) == 4857450
    assert 52.0 < gc_percent(sequence) < 53.0

    features, circular = read_gff(str(GFF))
    gene_count = sum(
        feature.feature_type in ["CDS", "pseudogene", "ncRNA", "tmRNA"]
        for feature in features
    )
    trna_count = sum(feature.feature_type == "tRNA" for feature in features)
    assert gene_count == 4597
    assert trna_count == 85
    assert circular[next(iter(records))] is True


def test_scan_lt2_genome():
    profiles = load_profiles(Path("data") / "tables")
    result = scan_genome(profiles, str(FASTA), str(GFF), top=100)
    assert result.candidates
    assert all(candidate.contig == "NC_003197.2" for candidate in result.candidates)
    assert all(candidate.length > 0 for candidate in result.candidates)


def test_fasta_only_scan_is_explicitly_fallback():
    profiles = load_profiles(Path("data") / "tables")
    result = scan_genome(profiles, str(FASTA), include_fasta_only=True, top=10)
    assert any("GFF not supplied" in warning for warning in result.warnings)
    assert len(result.candidates) <= 10
    assert all(candidate.source == "rule" for candidate in result.candidates)


def test_gc_calculation_ignores_ambiguous_bases():
    assert gc_percent("GCGCAT") == pytest.approx(66.6666667)
    assert gc_percent("NNNN") == 0.0


def test_parse_and_save_profiles(tmp_path):
    profiles = load_profiles(Path("data") / "tables")
    profiles_path = tmp_path / "profiles.json"
    save_profiles(profiles, profiles_path)
    assert profiles_path.exists()
    loaded = load_profiles_from_disk(profiles_path)
    assert len(loaded) == len(profiles)
    assert all(p.spi == q.spi for p, q in zip(profiles, loaded))


def test_cli_parse(tmp_path):
    profiles_path = tmp_path / "profiles.json"
    result = main(
        [
            "parse",
            "--reference-dir",
            "data/tables",
            "--output",
            str(profiles_path),
        ]
    )
    assert result == 0
    assert profiles_path.exists()
    profiles = load_profiles_from_disk(profiles_path)
    assert len(profiles) == 24


def test_cli_json(tmp_path):
    profiles_path = tmp_path / "profiles.json"
    main(
        [
            "parse",
            "--reference-dir",
            "data/tables",
            "--output",
            str(profiles_path),
        ]
    )

    output = tmp_path / "result.json"
    assert (
        main(
            [
                "scan",
                "--fasta",
                str(FASTA),
                "--gff",
                str(GFF),
                "--profiles",
                str(profiles_path),
                "--format",
                "json",
                "--top",
                "5",
                "--output",
                str(output),
            ]
        )
        == 0
    )
    report = json.loads(output.read_text())
    assert "candidates" in report
    assert len(report["candidates"]) <= 5


def test_cli_tsv_output_creates_resolved_parent_directory(tmp_path):
    profiles_path = tmp_path / "profiles.json"
    main(
        [
            "parse",
            "--reference-dir",
            "data/tables",
            "--output",
            str(profiles_path),
        ]
    )

    output = tmp_path / "nested" / "candidates.tsv"
    assert (
        main(
            [
                "scan",
                "--fasta",
                str(FASTA),
                "--gff",
                str(GFF),
                "--profiles",
                str(profiles_path),
                "--format",
                "tsv",
                "--top",
                "5",
                "--output",
                str(output),
            ]
        )
        == 0
    )
    assert output.is_file()
    frame = pd.read_csv(output, sep="\t")
    assert len(frame) <= 5
    assert "candidate_id" in frame.columns
