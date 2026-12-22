from __future__ import annotations

import logging
import re
from collections import defaultdict
from pathlib import Path

import pyabpoa
import pyhmmer
from Bio import SeqIO
from Bio.Seq import Seq

from .models import Feature, HmmMatch

MIN_TRNA_SCORE = 40.0
MIN_TRNA_COVERAGE = 0.70
MIN_TRNA_SCORE_MARGIN = 5.0
MAX_TRNA_EVALUE = 0.01

MIN_PROT_SCORE = 100.0
MIN_PROT_COVERAGE = 0.80
MIN_PROT_SCORE_MARGIN = 20.0
MAX_PROT_EVALUE = 0.001


def get_alphabet(reftype: str) -> pyhmmer.easel.Alphabet:
    if reftype == "trna":
        return pyhmmer.easel.Alphabet.dna()
    elif reftype == "protein":
        return pyhmmer.easel.Alphabet.amino()
    else:
        raise ValueError(f"Unknown reftype: {reftype}")


def build_hmm(reference: Path, reftype: str = "trna") -> list[pyhmmer.plan7.HMM]:
    groups: dict[str, list[str]] = defaultdict(list)
    for record in SeqIO.parse(reference, "fasta"):
        if reftype == "trna":
            match = re.search(r"(?:^|_)tRNA-([A-Za-z0-9]+)-[ACGTN]+-", record.id)
            if match is None:
                raise ValueError(f"Unrecognized tRNA reference header: {record.id}")
            family = match.group(1)
            if family == "Und":
                continue
        else:
            match = record.id.split("_")[-1]
            if match is None:
                raise ValueError(f"Unrecognized protein reference header: {record.id}")
            family = match
        sequence = str(record.seq).upper()
        if not sequence:
            raise ValueError(
                f"Invalid DNA sequence in {reftype} reference {record.id}, record empty"
            )
        if reftype == "trna" and not set(sequence) <= set("ACGTN"):
            raise ValueError(
                f"Invalid DNA sequence in {reftype} reference {record.id}, contains non-ACGTN characters"
            )
        if reftype == "protein" and not set(sequence) <= set("ACDEFGHIKLMNPQRSTUVWY"):
            raise ValueError(
                f"Invalid protein sequence in {reftype} reference {record.id}, contains non-amino acid characters"
            )
        groups[family].append(sequence)

    if not groups:
        raise ValueError(f"No assigned {reftype} sequences found in {reference}")

    alphabet = get_alphabet(reftype)
    builder = pyhmmer.plan7.Builder(alphabet, seed=42)
    background = pyhmmer.plan7.Background(alphabet)

    models = []
    for family, sequences in sorted(groups.items()):
        if reftype == "protein":
            pass
        if len(sequences) == 1:
            aligned = sequences
        else:
            is_aa = reftype == "protein"
            aligned = (
                pyabpoa.msa_aligner(is_aa=is_aa)
                .msa(sequences, out_cons=False, out_msa=True)
                .msa_seq
            )
        prefix = "tRNA-" if reftype == "trna" else ""
        msa = pyhmmer.easel.TextMSA(
            name=f"{prefix}{family}".encode(),
            sequences=[
                pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=sequence)
                for i, sequence in enumerate(aligned)
            ],
        )
        hmm, _, _ = builder.build_msa(msa.digitize(alphabet), background)
        models.append(hmm)
    return models


def match_hmm(
    models: list[pyhmmer.plan7.HMM],
    records: dict[str, str],
    features: list[Feature],
    reftype: str,
) -> dict[Feature, HmmMatch]:

    logger = logging.getLogger(__name__)
    alphabet = get_alphabet(reftype)

    # Filter for candidate features from the list of all features
    if reftype == "trna":
        candidate_features = [
            feature for feature in features if feature.feature_type == "tRNA"
        ]
    elif reftype == "protein":
        candidate_features = [
            feature for feature in features if feature.feature_type == "CDS"
        ]
    else:
        raise ValueError(f"Unknown reftype: {reftype}")
    if not candidate_features:
        return {}

    # Extract sequences from target features, process if necessary
    targets = []
    for index, feature in enumerate(candidate_features):
        if feature.contig not in records:
            raise ValueError(
                f"{reftype} contig {feature.contig!r} is missing from FASTA"
            )
        sequence = records[feature.contig]
        if not 0 <= feature.start < feature.end <= len(sequence):
            raise ValueError(f"Invalid {reftype} coordinates for {feature}")
        if feature.strand not in {"+", "-"}:
            raise ValueError(f"Unknown {reftype} strand for {feature}")
        subsequence = sequence[feature.start : feature.end]
        if feature.strand == "-":
            subsequence = str(Seq(subsequence).reverse_complement())
        if reftype == "trna":
            subsequence = subsequence.upper()
        else:
            if len(subsequence) % 3 != 0:
                subsequence = subsequence[: len(subsequence) - (len(subsequence) % 3)]
            subsequence = str(Seq(subsequence).translate())
        targets.append(
            pyhmmer.easel.TextSequence(
                name=str(index).encode(), sequence=subsequence
            ).digitize(alphabet)
        )

    # Perform HMM search against the extracted target sequences
    matches: dict[int, dict[str, HmmMatch]] = defaultdict(dict)
    if reftype == "trna":
        results = pyhmmer.hmmer.nhmmer(
            models,
            targets,
            cpus=1,
            strand="watson",
            E=MAX_TRNA_EVALUE,
            incE=MAX_TRNA_EVALUE,
        )
    elif reftype == "protein":
        results = pyhmmer.hmmer.hmmsearch(
            models, targets, cpus=1, E=MAX_PROT_EVALUE, incE=MAX_PROT_EVALUE
        )
    for model, hits in zip(models, results):
        for hit in hits:
            alignment = hit.best_domain.alignment
            coverage = (alignment.hmm_to - alignment.hmm_from + 1) / model.M
            max_eval = MAX_TRNA_EVALUE if reftype == "trna" else MAX_PROT_EVALUE
            min_coverage = MIN_TRNA_COVERAGE if reftype == "trna" else MIN_PROT_COVERAGE
            if hit.evalue <= max_eval and coverage >= min_coverage:
                family = str(model.name)
                family_matches = matches[int(hit.name)]
                previous = family_matches.get(family)
                if previous is None or hit.score > previous.score:
                    family_matches[family] = HmmMatch(
                        family, hit.score, hit.evalue, coverage
                    )

    selected = {}
    for index, family_matches in matches.items():
        hits = sorted(family_matches.values(), key=lambda hit: hit.score, reverse=True)
        min_score = MIN_TRNA_SCORE if reftype == "trna" else MIN_PROT_SCORE
        min_score_margin = (
            MIN_TRNA_SCORE_MARGIN if reftype == "trna" else MIN_PROT_SCORE_MARGIN
        )
        if hits[0].score < min_score or (
            len(hits) > 1 and hits[0].score - hits[1].score < min_score_margin
        ):
            continue
        # deal with special tRNA families fMet, Ile2
        if reftype == "trna":
            family_name = hits[0].family.replace("fMet", "Met").rstrip("2")
            if candidate_features[index].product != family_name:
                logger.warning(
                    f"""
                    Gene product {candidate_features[index].product} does not match HMM family {hits[0].family}
                    for feature {candidate_features[index]!r}. The entry is still recorded as potential anchor.""",
                )
        selected[candidate_features[index]] = hits[0]
    logger.info(
        f"Assigned HMM families to {len(selected)} of {len(candidate_features)} annotated {reftype}s"
    )
    return selected
