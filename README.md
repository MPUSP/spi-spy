# SPI-Spy

SPI-Spy is a computational tool for detection of _Salmonella_ Pathogenicity Islands (SPIs).

[![Test](https://github.com/MPUSP/spi-spy/actions/workflows/testing.yml/badge.svg)](https://github.com/MPUSP/spi-spy/actions/workflows/testing.yml)
![GitHub last commit](https://img.shields.io/github/last-commit/MPUSP/spi-spy)

## Background

SPI-Spy is designed as a standalone Python package for rule-based
screening of known _Salmonella_ pathogenicity islands.
It is based on the data collected for the excellent review article by [Sia et al., 2025](https://www.sciencedirect.com/science/article/pii/S0966842X25000381), which lists and examines in great detail the 24 so-far characterized SPIs.

Running SPI-Spy on the *Salmonella enterica* ser. Typhimurium strain LT2 genome, reveals 8 potential SPIs:

![](data/images/plot_overview.png "SPI Overview")

Detailed genome tracks of the potential SPIs are included in the HTML report produced by SPI-Spy:

![](data/images/plot-SPI-1.png "SPI-1")
![](data/images/plot-SPI-2.png "SPI-2")
![](data/images/plot-SPI-3.png "SPI-3")
![](data/images/plot-SPI-5.png "SPI-5")
![](data/images/plot-SPI-14.png "SPI-14")
![](data/images/plot-SPI-24.png "SPI-24")

## How it works

### Data import and preprocessing

Input GFF records are converted to:

- single features (CDS, tRNAs, ncRNAs, pseudogenes)
- each with their corresponding `Name`, `gene`, `locus_tag`, and `product` if available
- contig and strand coordinate information

The GFF annotation is used to match gene names to known SPIs and their associated features.

### Detection by anchors

For all currently known SPIs, the tool searches for candidate regions in the genome based on insertion-site features including tRNAs and homologous proteins.

Candidate anchors are searched using the following approach:

1. Search GFF for exact known insertion-site genes, tRNAs, or locus tags.
2. Construct candidate intervals from matching anchor pairs, make a guess if just one anchor is found
3. Filter intervals based on matching target criteria (length range, GC, range, enclosed virulence genes)

#### ...matching feature name

Systematic tRNA names (e.g. `tRNA-Ile2`) are used to match known tRNA families.
Protein features are matched using their trivial gene names, for example `fhlA` and `mutS` for SPI-1.

#### ...matching feature sequence

By default, a **tRNA sequence** definition in FASTA format, downloaded from [GtRNAdb](https://gtrnadb.ucsc.edu/genomes/bacteria/Salm_ente_enterica_serovar_Typhimurium_LT2/Salm_ente_enterica_serovar_Typhimurium_LT2-summary.html), is provided with this tool.
It contains a complete set of tRNA sequences from *S. enterica* strain LT2.

However, you can also pass a custom list of tRNA sequences in FASTA format using the `--trna-reference` option.
This file must have tRNAscan-SE-style identifiers containing the pattern 
`tRNA-<family>-<anticodon>-`, as in the supplied file.

tRNA sequences are grouped by amino acid, aligned with `pyabpoa`, and used to 
build nucleotide profile HMMs with PyHMMER once per scan.
Undetermined tRNAs are silently excluded.
Singleton families produce single-sequence profiles.

The HMMs search the strand-corrected genome sequence of **annotated GFF tRNAs**,
not the entire genome. The best family is retained only if it has a score of
at least 40 bits, E-value at most 0.01, at least 70% model coverage, and a
5-bit lead over the next eligible family.
A tRNA-family match complements name matching for anchors, so matching by name still takes precedence.
That means, it is possible to have a differently named feature matched by sequence HMM and it will be used as a valid anchor under the HMM profile's name. A feature with a matching name on the other hand, but without matching HMM profile will also be used as anchor under the original name, which can be a source for false-positives.

The same reasoning applies to protein features, where sequence-based HMM matching can complement or override name-based matching. Here, a protein reference can be supplied in FASTA format using the `--protein-reference` option, and entries must follow the naming pattern `<arbitrary_annotation>_<gene_name>`. The `gene_name` suffix is then matched against the target genome.

### Detection by virulence genes

SPI candidates are filtered and possibly refined by --among others-- the virulence genes that are located within their boundaries.

1. Virulence genes are matched by name, locus-tag or other aliases
2. Virulence genes are matched by sequence (not yet implemented)
3. The more complete the set of enclosed virulence factors is, the higher the score

Overlapping candidates on the same contig are treated as redundant when their
shared sequence covers at least 50% of the shorter interval. Candidates are
selected greedily by the number of matching profile genes, with score as a
tie-breaker; only candidates that overlap a selected candidate are removed.
This applies across SPI profiles.

### Output

For each candidate SPI, a number of features is reported.

- SPI candidate length (absolute and percent of reference)
- GC content of candidate interval and flanks
- gene-name match count and fraction
- unmatched SPI proteins
- insertion anchors (e.g. typical tRNA sites)
- quality metrics: precision and recall
- combined score and confidence class

For output format, the user can specify any or all of:

- `tsv` - tab-separated values
- `json` - JSON format
- `gff` - GFF format (e.g. importable in gene browsers)

GFF candidate coordinates are 1-based and inclusive, matching the reported
candidate start and end.

With `--plot`, each reported candidate also gets an interactive HTML plot of
the candidate and all GFF features overlapping it or its 2,000 bp flanks.
Plots use the [`Pyrangeyes`](https://github.com/pyranges/pyrangeyes) package to export interactive HTML plots using plotly (`<output>.plots.html`).
This option requires both `--gff` and `--output`; alternative candidates are not plotted.

### Confidence classes

- **strong**: score >= 0.85 and gene recall >= 0.5
- **moderate**: score >= 0.65 and gene recall >= 0.25
- **weak**: score >= 0.5 and gene recall > 0
- **insufficient**: all other cases

### Limitations

- SPI-Spy relies on reference SPI profiles and may not detect novel or highly divergent SPIs.
- Accuracy depends on the quality of the input genome assembly and annotation.
- Detection is mainly based on matching gene names/aliases, and may miss SPIs in genomes where unconventional names are used. We can therefore expect a certain proportion of false-negatives (missed SPIs).
- A second layer of detection is added by matching tRNA or protein feature sequences of the anchors, using pyHMMER. However this depends highly on the input reference, which is currently limited to *Salmonella enterica* strain LT2.
- Also, sequence profile detection does not carry out a de-novo search of possible featues, but only compares HMM profiles against the list of annotated features in the target genome. An anchor that is not annotated can not be found.

### All CLI parameters

The SPI-Spy command-line interface (CLI) provides two subcommands. Use
`spi-spy --help` or `spi-spy <subcommand> --help` to display help.

#### `spi-spy scan`

Scans a genome for SPI candidates.

| Parameter              | Description                                             | Default          |
| ---------------------- | ------------------------------------------------------- | ---------------- |
| `--fasta`              | Input genome FASTA file. Required.                      | None             |
| `--gff`                | Input GFF3/GFF annotation.                              | None             |
| `--sources`            | Filter for GFF sources to import.                       | Genbank, RefSeq  |
| `--features`           | Filter for GFF features to import.                      | CDS, mRNA, ...   |
| `--profiles`           | Directory with parsed SPI profile JSON files.           | Bundled profiles |
| `--trna-reference`     | tRNA reference FASTA for HMM anchor matching.           | Off              |
| `--output`             | Output file prefix; Extensions are added automatically. | Standard output  |
| `--format`             | One or more output formats: `tsv`, `json`, `gff`.       | `tsv`            |
| `--top`                | Maximum number of candidates to report.                 | No limit         |
| `--neighbor-window`    | Length of flanking regions for GC calculation.          | `5000`           |
| `--length-tolerance`   | Tolerance for profile's minimum and maximum lengths.    | `0.20`           |
| `--minimum-confidence` | Minimum confidence, e.g. `insufficient`.                | `weak`           |
| `--include-fasta-only` | Flag accepted by the parser, but currently unused.      | Off              |
| `--plot`               | Save plots for each SPI; requires `--gff`/`--output`.   | Off              |
| `-h`, `--help`         | Show subcommand help and exit.                          | —                |

#### `spi-spy parse`

Parses the [Sia et al., 2025](https://www.sciencedirect.com/science/article/pii/S0966842X25000381) reference tables to construct SPI profiles.

| Parameter         | Description                          | Default                           |
| ----------------- | ------------------------------------ | --------------------------------- |
| `--reference-dir` | Directory containing SPI CSV tables. | `data/tables`                     |
| `--output`        | Output file prefix for JSON files.   | `data/profiles/SPI-<number>.json` |
| `-h`, `--help`    | Show subcommand help and exit.       | —                                 |

To scan with newly parsed profiles instead of the bundled profiles, pass their
directory to `spi-spy scan --profiles data/profiles/`.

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

### From PyPI

You can install the latest release of SPI-Spy from PyPI using pip:

```bash
pip install spi-spy
```

Download test data from the project's [GitHub repository](https://github.com/MPUSP/spi-spy):

```bash
curl -LO https://raw.githubusercontent.com/MPUSP/spi-spy/refs/heads/main/data/genomes/genomic.fna
curl -LO https://raw.githubusercontent.com/MPUSP/spi-spy/refs/heads/main/data/genomes/genomic.gff
```

Run a test scan:

```bash
spi-spy scan \
  --fasta ./genomic.fna \
  --gff ./genomic.gff \
  --format tsv gff \
  --output tests/result
```

### From GitHub

To run the tool locally, clone the repository and install the package in editable mode:

```bash
git clone https://github.com/MPUSP/spi-spy.git
cd spi-spy
```

```bash
pip install -e .
```

For development, use the Pixi tasks (`pixi run tests`, `pixi run check`, and
`pixi run format`) which will automatically handle the requiured dependencies.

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
from spi_spy import scan_genome
from spi_spy.references import load_bundled_profiles

profiles = load_bundled_profiles()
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
- AI contribution: AI was used for the initial planning and drafting of the tool. Detailed implementation, testing, and inspection of every line of code was performed by the author(s).

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

The training data that is used for detection of SPIs, mainly the SPI reference tables provided by the study of [Sia et al., 2025](https://www.sciencedirect.com/science/article/pii/S0966842X25000381) is included in a slightly reformatted form in the `data/tables` directory. These tables are licensed under their own terms, the Creative Commons CC-BY license, which "permits unrestricted use, distribution, and reproduction in any medium, provided the original work is properly cited" (quote from [Creative Commons](https://creativecommons.org/licenses/by/4.0/)).

## Citations

Cheryll M. Sia, Jaclyn S. Pearson, Benjamin P. Howden, Deborah A. Williamson, Danielle J. Ingle. *Salmonella pathogenicity islands in the genomic era*, Trends in Microbiology, Volume 33, Issue 7, **2025**.
https://doi.org/10.1016/j.tim.2025.02.007.
https://www.sciencedirect.com/science/article/pii/S0966842X25000381
