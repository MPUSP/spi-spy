from __future__ import annotations

import csv
import json
import re
from importlib.resources import files
from pathlib import Path

from .models import SPIProfile


def resolve_tables(reference_dir: Path) -> tuple[Path, Path]:
    if reference_dir.exists():
        s1 = reference_dir / "Sia_et_al_Salmonella_pathogenicity_islands_tableS1.csv"
        s2 = reference_dir / "Sia_et_al_Salmonella_pathogenicity_islands_tableS2.csv"
        if s1.exists() and s2.exists():
            return s1, s2
        else:
            raise FileNotFoundError(f"No SPI reference tables found in {reference_dir}")
    else:
        raise FileNotFoundError(f"Directory {reference_dir} does not exist")


def _parse_range(
    value: str, length: bool
) -> tuple[int | float | None, int | float | None]:
    numbers = [float(number) for number in re.findall(r"\d+(?:\.\d+)?", value)]
    if len(numbers) < 2:
        return None, None
    if length:
        if "-" in value and re.search(r"\bkb\b", value, re.IGNORECASE):
            numbers = [number * 1000 for number in numbers]
        return int(numbers[0]), int(numbers[-1])
    return numbers[0], numbers[-1]


def _aliases(value: str) -> list[str]:
    aliases: set[str] = set()
    for part in re.split(r"[;/]|\bor\b", value, flags=re.IGNORECASE):
        part = re.sub(r"\([^)]*\)", " ", part)
        trna_pattern = r"\b(tRNA-like sequence|tRNA|transfer-messenger RNA)\b"
        if re.findall(trna_pattern, part, re.IGNORECASE):
            part = re.sub(
                trna_pattern,
                "",
                part,
                flags=re.IGNORECASE,
            )
            part = re.sub(r"\s+", " ", part).strip()
            if len(part) > 3 and part[-1].isupper() and not part.isupper():
                part = part[:3]
            aliases.add(f"tRNA-{part.capitalize()}")
            continue
        part = re.sub(r"\s+", " ", part).strip()
        if part:
            aliases.add(part)
    return sorted(aliases)


def _insertion_sites(value: str) -> dict[str, list[str]]:
    site_1, separator, site_2 = value.partition(",")
    return {
        "site_1": _aliases(site_1),
        "site_2": _aliases(site_2) if separator else [],
    }


def parse_profiles(reference_dir: Path) -> list[SPIProfile]:
    s1, s2 = resolve_tables(reference_dir)
    with s1.open("r", newline="", encoding="utf-8-sig") as handle:
        s1_rows = list(csv.DictReader(handle))
    with s2.open("r", newline="", encoding="utf-8-sig") as handle:
        s2_rows = list(csv.DictReader(handle))

    proteins: dict[str, list[list]] = {}
    for row in s2_rows:
        spi = row["SPI"].strip()
        prot_names = [row["Protein"].strip()]
        homolog_names = row["Homolog protein"].strip().split(", ")
        if homolog_names[0]:
            prot_names += homolog_names
        proteins.setdefault(spi, []).append(prot_names)

    profiles: list[SPIProfile] = []
    for row in s1_rows:
        spi = row["SPI"].strip()
        length_min, length_max = _parse_range(row["Approximate size"], True)
        gc_min, gc_max = _parse_range(row["% GC"], False)
        profiles.append(
            SPIProfile(
                spi=spi,
                insertion_sites=_insertion_sites(row.get("Insertion sites", "")),
                length_min=length_min,
                length_max=length_max,
                gc_min=gc_min,
                gc_max=gc_max,
                proteins=proteins.get(spi, []),
                species=row.get("Species", ""),
                subspecies=row.get("Subspecies", ""),
                serovars=row.get("Serovar", ""),
                source_text=row.get("Insertion sites", ""),
            )
        )

    return profiles


def _profile_to_dict(profile: SPIProfile) -> dict:
    """Convert an SPIProfile to a JSON-serializable dictionary."""
    return {
        "spi": profile.spi,
        "insertion_sites": profile.insertion_sites,
        "length_min": profile.length_min,
        "length_max": profile.length_max,
        "gc_min": profile.gc_min,
        "gc_max": profile.gc_max,
        "proteins": list(profile.proteins),
        "species": profile.species,
        "subspecies": profile.subspecies,
        "serovars": profile.serovars,
        "source_text": profile.source_text,
    }


def _dict_to_profile(data: dict) -> SPIProfile:
    """Convert a dictionary back to an SPIProfile."""
    return SPIProfile(
        spi=data["spi"],
        insertion_sites={
            site: list(aliases) for site, aliases in data["insertion_sites"].items()
        },
        length_min=data["length_min"],
        length_max=data["length_max"],
        gc_min=data["gc_min"],
        gc_max=data["gc_max"],
        proteins=data["proteins"],
        species=data["species"],
        subspecies=data["subspecies"],
        serovars=data["serovars"],
        source_text=data["source_text"],
    )


def save_profiles(profiles: list[SPIProfile], output_path: Path) -> None:
    """Save parsed SPI profiles to a JSON file."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    for profile in profiles:
        data = _profile_to_dict(profile)
        if profile.spi.startswith("SPI-"):
            filename = f"{profile.spi.replace('SPI-', '')}.json"
        else:
            filename = f"{profile.spi}.json"
        output_file = output_path.with_name(f"{output_path.stem}{filename}")
        with output_file.open("w", encoding="utf-8") as handle:
            json.dump(data, handle, indent=2)


def load_profiles_from_disk(profiles_path: Path) -> list[SPIProfile]:
    """Load pre-parsed SPI profiles from a directory containing JSON files."""
    if not profiles_path.exists():
        raise FileNotFoundError(f"Profiles directory not found: {profiles_path}")
    profiles = []
    for profile_file in profiles_path.glob("*.json"):
        with profile_file.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
        profiles.append(_dict_to_profile(data))
    return profiles


def load_bundled_profiles() -> list[SPIProfile]:
    """Load the reference profiles included with the package."""
    profiles_dir = files("spi_spy").joinpath("profiles")
    profiles = []
    for profile_file in profiles_dir.iterdir():
        if profile_file.is_file() and profile_file.name.endswith(".json"):
            with profile_file.open("r", encoding="utf-8") as handle:
                profiles.append(_dict_to_profile(json.load(handle)))
    if not profiles:
        raise FileNotFoundError("No bundled SPI reference profiles found")
    return profiles


def load_bundled_references(reftype: str) -> Path:
    """Load the reference files included with the package."""
    references_dir = files("spi_spy").joinpath("references")
    references = []
    for reference_file in references_dir.iterdir():
        if reference_file.is_file() and reference_file.name.endswith(f"{reftype}.fna"):
            references.append(reference_file)
    if not references:
        raise FileNotFoundError(
            f"No bundled FASTA references of type '{reftype}' found"
        )
    if len(references) > 1:
        raise ValueError(
            f"Multiple bundled FASTA references of type '{reftype}' found, expected only one"
        )
    return references[0]
