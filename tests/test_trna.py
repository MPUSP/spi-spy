import json
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from spi_spy.cli import main
from spi_spy.hmms import build_hmm, match_hmm
from spi_spy.intervals import candidate_intervals, feature_matches
from spi_spy.models import Feature, HmmMatch, SPIProfile

GENOME = Path(__file__).resolve().parents[1] / "data/genomes/"
REFERENCE = Path(__file__).resolve().parents[1] / "src/spi_spy/references/trnas.fna"


@pytest.fixture(scope="module")
def models():
    return build_hmm(REFERENCE)


def test_build_models_groups_variants_and_handles_singletons(models):
    by_name = {model.name: model for model in models}
    assert len(by_name) == 23
    assert by_name["tRNA-Ile"].nseq == 3
    assert by_name["tRNA-Met"].nseq == 2
    assert by_name["tRNA-Sec"].nseq == 1
    assert "tRNA-Und" not in by_name


def test_hmm_matching_uses_sequence_and_strand_not_gff_names(models):
    records = list(SeqIO.parse(REFERENCE, "fasta"))
    val = str(next(record.seq for record in records if "_tRNA-Val-" in record.id))
    ala = str(next(record.seq for record in records if "_tRNA-Ala-" in record.id))
    sequence = val + str(Seq(ala).reverse_complement()) + "N" * len(val)
    features = [
        Feature("chr", 0, len(val), "+", "tRNA", "wrong", product="tRNA-Ala"),
        Feature("chr", len(val), len(val) + len(ala), "-", "tRNA", "unknown"),
        Feature("chr", len(val) + len(ala), len(sequence), "+", "tRNA", "noise"),
    ]

    matches = match_hmm(models, {"chr": sequence}, features, "trna")

    assert matches[features[0]].family == "tRNA-Val"
    assert matches[features[1]].family == "tRNA-Ala"
    assert features[2] not in matches
    assert matches[features[0]].coverage >= 0.7
    assert feature_matches(["tRNA-Val"], features, matches) == [features[0]]


def test_hmm_matching_rejects_missing_contigs_and_invalid_coordinates(models):
    trna = Feature("missing", 0, 10, "+", "tRNA", "unknown")
    with pytest.raises(ValueError, match="missing from FASTA"):
        match_hmm(models, {"chr": "A" * 10}, [trna], "trna")
    with pytest.raises(ValueError, match="Invalid trna coordinates"):
        match_hmm(models, {"missing": "A" * 5}, [trna], "trna")


def test_ambiguous_family_hits_are_not_assigned(tmp_path):
    sequence = str(next(SeqIO.parse(REFERENCE, "fasta")).seq)
    reference = tmp_path / "ambiguous.fna"
    reference.write_text(f">tRNA-Ala-GGC-1\n{sequence}\n>tRNA-Val-GAC-1\n{sequence}\n")
    feature = Feature("chr", 0, len(sequence), "+", "tRNA", "unknown")
    assert match_hmm(build_hmm(reference), {"chr": sequence}, [feature], "trna") == {}


def test_hmm_anchors_report_evidence_and_generate_each_fallback():
    profile = SPIProfile(
        spi="SPI-test",
        insertion_sites={"site_1": ["tRNA-Val"], "site_2": []},
        length_min=100,
        length_max=100,
        gc_min=None,
        gc_max=None,
        proteins=[["gene"]],
    )
    first = Feature("chr", 200, 210, "+", "tRNA", "first")
    second = Feature("chr", 500, 510, "-", "tRNA", "second")
    match = HmmMatch("tRNA-Val", 60, 1e-10, 0.9)
    intervals = candidate_intervals(
        profile, "chr", "A" * 1000, [first, second], 0.2, {first: match, second: match}
    )

    assert {(start, end) for start, end, _ in intervals} == {
        (99, 210),
        (200, 311),
        (399, 510),
        (500, 611),
    }
    assert all("HMM:tRNA-Val" in anchors[0] for _, _, anchors in intervals)


def test_fallback_does_not_extend_outside_contig():
    profile = SPIProfile(
        spi="SPI-test",
        insertion_sites={"site_1": ["tRNA-Val"], "site_2": []},
        length_min=100,
        length_max=100,
        gc_min=None,
        gc_max=None,
        proteins=[["gene"]],
    )
    feature = Feature("chr", 20, 30, "+", "tRNA", "tRNA-Val")
    intervals = candidate_intervals(
        profile,
        "chr",
        "A" * 200,
        [feature],
        0.2,
        {feature: HmmMatch("tRNA-Val", 60, 1e-10, 0.9)},
    )
    assert [(start, end) for start, end, _ in intervals] == [(20, 131)]


def test_reference_rejects_unrecognized_headers(tmp_path):
    reference = tmp_path / "bad.fna"
    reference.write_text(">unknown\nACGT\n")
    with pytest.raises(ValueError, match="Unrecognized tRNA reference header"):
        build_hmm(reference)


def test_cli_scan_reports_hmm_anchor_evidence(tmp_path):
    output = tmp_path / "scan"
    main(
        [
            "scan",
            "--fasta",
            str(GENOME / "genomic.fna"),
            "--gff",
            str(GENOME / "genomic.gff"),
            "--trna-reference",
            str(REFERENCE),
            "--format",
            "json",
            "--output",
            str(output),
        ]
    )
    result = json.loads(output.with_suffix(".json").read_text())
    assert any(
        "HMM:tRNA-Val" in anchor
        for candidate in result["candidates"]
        for anchor in candidate["insertion_site_matches"]
    )
