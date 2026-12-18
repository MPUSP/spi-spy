import json
from dataclasses import replace
from pathlib import Path

import pyranges1 as pr
import pytest

from spi_spy.cli import main
from spi_spy.io import read_fasta, read_gff, write_gff
from spi_spy.models import Candidate, ScanResult
from spi_spy.plotting import plot_candidates
from spi_spy.references import (
    load_bundled_profiles,
    load_profiles_from_disk,
    parse_profiles,
    save_profiles,
)
from spi_spy.refine import deduplicate_candidates
from spi_spy.scanner import gc_percent, scan_genome

ROOT = Path(__file__).resolve().parents[1]
FASTA = ROOT / "data" / "genomes" / "genomic.fna"
GFF = ROOT / "data" / "genomes" / "genomic.gff"
GFF_SOURCES = ["RefSeq", "GenBank"]
GFF_FEATURES = ["region", "CDS", "pseudogene", "ncRNA", "tmRNA", "tRNA"]


@pytest.fixture
def candidate():
    return Candidate(
        candidate_id="first",
        spi="SPI-1",
        confidence="strong",
        score=0.9,
        contig="chr1",
        start=1,
        end=100,
        strand="+",
        length=100,
        gc_percent=50,
        flanking_gc_percent=50,
        gc_delta=0,
        length_ratio=1,
        insertion_site_matches=(),
        matched_genes=("a", "b", "c"),
        unmatched_reference_genes=(),
        gene_match_count=3,
        reference_gene_count=3,
        gene_recall=1,
        gene_precision=1,
    )


def test_deduplicate_spi_and_contig_specific(candidate):
    alt = replace(
        candidate,
        candidate_id="alternative",
        spi="SPI-1",
        start=51,
        end=150,
        score=0.9,
        gene_match_count=2,
        matched_genes=("a", "b"),
    )
    other_contig = replace(candidate, candidate_id="other", contig="chr2")
    best, alternative = deduplicate_candidates([candidate, alt, other_contig])
    assert best == [
        candidate,
        other_contig,
    ]
    assert alternative == [alt]


def test_deduplicate_with_mutiple_overlaps(candidate):
    middle = replace(candidate, candidate_id="middle", start=51, end=150, score=0.8)
    last = replace(candidate, candidate_id="last", start=101, end=200, score=0.7)
    best, alternative = deduplicate_candidates([last, middle, candidate])
    assert best == [candidate, middle]
    assert alternative == [last]


def test_deduplicate_for_same_score_prefer_longer(candidate):
    contained = replace(candidate, candidate_id="contained", start=2, end=98)
    shifted = replace(candidate, candidate_id="shifted", start=5, end=104)
    best, alternative = deduplicate_candidates([candidate, contained, shifted])
    assert best == [candidate]
    assert alternative == [contained, shifted]


def test_reference_tables_cover_24_spis():
    profiles = parse_profiles(Path("data") / "tables")
    assert len(profiles) == 24
    assert {profile.spi for profile in profiles} == {
        f"SPI-{number}" for number in range(1, 25)
    }


def test_insertion_sites_are_grouped_into_two_alias_lists():
    profiles = {
        profile.spi: profile for profile in parse_profiles(Path("data") / "tables")
    }

    assert profiles["SPI-3"].insertion_sites == {
        "site_1": ["selC"],
        "site_2": ["eamA", "yicL"],
    }
    assert profiles["SPI-11"].insertion_sites == {
        "site_1": ["argT", "argU", "argV", "argW", "argX", "argY", "argZ"],
        "site_2": ["autotransporter domain", "icd", "kdsA"],
    }
    assert profiles["SPI-20"].insertion_sites == {
        "site_1": ["aspV"],
        "site_2": [],
    }


def test_lt2_fasta_and_gff_parsing():
    records = read_fasta(FASTA)
    assert len(records) == 2
    sequence = records["NC_003197.2"]
    assert len(sequence) == 4857450
    assert 52.0 < gc_percent(sequence) < 53.0

    features, circular = read_gff(GFF, GFF_SOURCES, GFF_FEATURES)
    gene_count = sum(
        feature.feature_type in ["CDS", "pseudogene", "ncRNA", "tmRNA"]
        for feature in features
    )
    trna_count = sum(feature.feature_type == "tRNA" for feature in features)
    assert gene_count == 4599
    assert trna_count == 85
    print(circular)
    assert circular[next(iter(records))] is True


def test_scan_lt2_genome():
    profiles = parse_profiles(Path("data") / "tables")
    result = scan_genome(profiles, FASTA, GFF, GFF_SOURCES, GFF_FEATURES, top=100)
    assert result.candidates
    assert all(candidate.contig == "NC_003197.2" for candidate in result.candidates)
    assert all(candidate.length > 0 for candidate in result.candidates)


def test_gc_calculation_ignores_ambiguous_bases():
    assert gc_percent("GCGCAT") == pytest.approx(66.6666667)
    assert gc_percent("NNNN") == 0.0


def test_parse_and_save_profiles(tmp_path):
    profiles = parse_profiles(Path("data") / "tables")
    profiles_prefix = tmp_path / "SPI-"
    save_profiles(profiles, profiles_prefix)
    assert any(profiles_prefix.parent.glob("*.json"))
    loaded = load_profiles_from_disk(profiles_prefix.parent)
    profiles = sorted(profiles, key=lambda p: int(p.spi.lstrip("SPI-")))
    loaded = sorted(loaded, key=lambda p: int(p.spi.lstrip("SPI-")))
    assert len(loaded) == len(profiles)
    assert all(p.spi == q.spi for p, q in zip(profiles, loaded))
    assert all(p.insertion_sites == q.insertion_sites for p, q in zip(profiles, loaded))


def test_bundled_profiles_match_reference_tables():
    bundled = {profile.spi: profile for profile in load_bundled_profiles()}
    parsed = {profile.spi: profile for profile in parse_profiles(ROOT / "data/tables")}
    assert len(bundled) == 24
    assert bundled == parsed


def test_cli_scan_uses_bundled_profiles_outside_repository(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    output = tmp_path / "result.json"
    assert (
        main(
            [
                "scan",
                "--fasta",
                str(FASTA),
                "--gff",
                str(GFF),
                "--format",
                "json",
                "--top",
                "1",
                "--output",
                str(output),
            ]
        )
        == 0
    )
    assert len(json.loads(output.read_text())["candidates"]) == 1


def test_cli_scan_reports_missing_custom_profiles(tmp_path):
    assert (
        main(
            [
                "scan",
                "--fasta",
                str(FASTA),
                "--gff",
                str(GFF),
                "--profiles",
                str(tmp_path / "missing"),
            ]
        )
        == 2
    )


def test_cli_parse(tmp_path):
    profiles_prefix = tmp_path / "SPI-"
    result = main(
        [
            "parse",
            "--reference-dir",
            "data/tables",
            "--output",
            str(profiles_prefix),
        ]
    )
    assert result == 0
    assert profiles_prefix.parent.exists()
    profiles = load_profiles_from_disk(profiles_prefix.parent)
    assert len(profiles) == 24


def test_cli_json(tmp_path):
    profiles_prefix = tmp_path / "SPI-"
    main(
        [
            "parse",
            "--reference-dir",
            "data/tables",
            "--output",
            str(profiles_prefix),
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
                str(profiles_prefix.parent),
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


def test_write_gff(tmp_path, candidate):
    first = replace(
        candidate,
        candidate_id="first;=,%\t",
        matched_genes=("a,b", "c;d"),
        length_ratio=None,
        strand="-",
    )
    second = replace(candidate, contig="chr2", candidate_id="second", start=20)
    result = ScanResult((second, first), (), {})
    gff_test = write_gff(result)
    gff_out = tmp_path / "nested" / "result.gff"
    assert write_gff(result, gff_out) == str(gff_out.resolve())
    assert gff_out.read_text() == gff_test
    gff_reimported = pr.read_gff3(gff_out)
    assert gff_reimported[["Chromosome", "Start", "End", "Strand"]].values.tolist() == [
        ["chr1", 0, 100, "-"],
        ["chr2", 19, 100, "+"],
    ]


def test_plot_candidates_and_features(tmp_path, candidate):
    gff = tmp_path / "annotations.gff"
    fasta = tmp_path / "genome.fna"
    fasta.write_text(">chr1\n" + "GCAT" * 1000 + "\n>chr2\n" + "GCAT" * 10 + "\n")
    records = [
        f"chr1\ttest\tgene\t{10 + i * 10}\t{15 + i * 10}\t.\t+\t0\tName=gene{i};gene=g{i};locus_tag=lt{i}"
        for i in range(30)
    ]
    records += [
        "chr1\ttest\ttRNA\t2099\t2101\t.\t-\t.\tName=boundary;gene=boundary;locus_tag=lt_boundary;",
        "chr1\ttest\tgene\t2101\t2110\t.\t+\t0\tName=outside;locus_tag=lt_outside",
        "chr2\ttest\tgene\t1\t10\t.\t+\t0\tName=other;locus_tag=lt_other",
    ]
    gff.write_text("##gff-version 3\n" + "\n".join(records) + "\n")
    path = plot_candidates(
        (candidate, replace(candidate, contig="missing")),
        gff,
        fasta,
        tmp_path / "result.tsv",
    )
    assert path[0].name == "result.plots.html"


def test_cli_plot_requires_output_and_gff():
    with pytest.raises(SystemExit) as error:
        main(["scan", "--fasta", "genome.fna", "--plot"])
    assert error.value.code == 2
