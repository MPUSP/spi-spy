# SPI-Spy

SPI-Spy is a computational tool for detection of _Salmonella_ Pathogenicity Islands (SPIs).

[![Test](https://github.com/MPUSP/spi-spy/actions/workflows/testing.yml/badge.svg)](https://github.com/MPUSP/spi-spy/actions/workflows/testing.yml)
![GitHub last commit](https://img.shields.io/github/last-commit/MPUSP/spi-spy)

## Background

SPI-Spy is designed as a standalone Python package for rule-based
screening of known _Salmonella_ pathogenicity islands. It is based on the data collected for the excellent review article by [Sia et al., 2025](https://www.sciencedirect.com/science/article/pii/S0966842X25000381), which lists and examines in great detail the 24 so-far charachterized SPIs.

## How it works

### Data import and preprocessing

Input GFF records are converted to:

- genes and their `Name`, `gene`, `locus_tag`, and `product`
- tRNAs and their names/aliases
- CDS features and their parent genes
- contig and strand coordinates

GFF annotation is used to match gene names to known SPIs and their associated features.

### Detection by anchors

For all currently known SPIs, the tool searches for candidate regions in the genome based on insertion-site features, flanking tRNAs, and homologous proteins.

Candidate anchors are searched in two ways:

1. Search GFF for exact known insertion-site genes, tRNAs, or locus tags.
2. Search GFF and FASTA-derived CDS names for exact or conservative homolog
   matches to known SPI member proteins.

An insertion site can produce a pair of flanking anchors, a single anchor, or
an interval around an anchor if the second side is absent.

### Detection by genome sequence

For each contig:

- GC content is calculated for candidate windows and their neighboring windows using a 100 bp interval (or custom length)
- Intervals that fall within the reference size range are identified
- Candidate intervals are expanded only when GFF boundaries provide a defensible gene start or end

Candidate intervals will be clipped to contig boundaries. Circular contigs will
be examined with wrap-around support.

### Output

For each candidate SPI, a number of features are reported.

- exact gene-name match count and fraction
- S2 protein match count and fraction
- homolog match count and fraction
- unmatched SPI proteins
- extra candidate genes
- quality metrics: precision and recall

For output format, the user can specify any or all of:

- `tsv` - tab-separated values
- `json` - JSON format
- `gff` - GFF format (e.g. importable in gene browsers)

### Confidence classes

- **strong**: multiple independent evidence classes, especially anchors plus
  a substantial protein match
- **moderate**: anchoring or protein evidence plus size/GC support
- **weak**: only size/GC or one partial evidence category
- **insufficient**: FASTA-only evidence with no integration-site or protein
  support

## Structure

- `data/` - contains input data
- `docs/` - contains additional documentation
- `src/` - contains the source code for SPI-Spy
- `tests/` - contains test cases for SPI-Spy
- `.gitignore` - list of ignored files for git commits
- `pyproject.toml` - configuration file for the Python project, including [pixi](https://pixi.prefix.dev) tasks for testing
- `LICENSE` - the license file for the project (MIT License)
- `README.md` - this documentation

## Installation

### From GitHub

To test or run the tool locally, clone the repository and install the package in editable mode:

```bash
git clone https://github.com/MPUSP/spi-spy.git
cd spi-spy
```

```bash
pip install -e .
```

Run a test with locally available data:

```bash
spi-spy scan \
  --fasta data/genomes/genomic.fna \
  --gff data/genomes/genomic.gff \
  --format tsv gff \
  --output tests/result
```

Run a test using the python API:

```python
from pathlib import Path
from spi_spy import scan_genome
from spi_spy.references import load_profiles_from_disk

profiles = load_profiles_from_disk(Path("data/profiles/profiles.json"))
result = scan_genome(
    profiles=profiles,
    fasta="data/genomes/genomic.fna",
    gff="data/genomes/genomic.gff",
)

for candidate in result.candidates:
    print(
        candidate.spi, candidate.contig, candidate.start, candidate.end, candidate.score
    )
```

## Authors

- Dr. Michael Jahn
  - Affiliation: [Max-Planck-Unit for the Science of Pathogens](https://www.mpusp.mpg.de/) (MPUSP), Berlin, Germany
  - ORCID profile: https://orcid.org/0000-0002-3913-153X
  - github page: https://github.com/m-jahn
- AI disclosure: AI was used for the initial planning and drafting of the tool. Detailed implementation, testing, and inspection of every line of code was performed by the author(s).

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

The training data that is used for detection of SPIs, mainly the SPI reference tables provided by the study of [Sia et al., 2025](https://www.sciencedirect.com/science/article/pii/S0966842X25000381) is included in a slightly reformatted form in the `data/tables` directory. These tables are licensed under their own terms, the Creative Commons CC-BY license, which "permits unrestricted use, distribution, and reproduction in any medium, provided the original work is properly cited" (quote from [Creative Commons](https://creativecommons.org/licenses/by/4.0/)).

## Citations

Cheryll M. Sia, Jaclyn S. Pearson, Benjamin P. Howden, Deborah A. Williamson, Danielle J. Ingle. *Salmonella pathogenicity islands in the genomic era*, Trends in Microbiology, Volume 33, Issue 7, **2025**.
https://doi.org/10.1016/j.tim.2025.02.007.
https://www.sciencedirect.com/science/article/pii/S0966842X25000381
