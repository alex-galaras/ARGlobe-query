# ARGlobe-query
Find antibiotic resistance genes (ARGs) in your sequences with the rules of the ARGlobe catalog, and see where the same variants occur worldwide.

`arglobe_finder` searches genomes, MAGs, metagenome assemblies, genes or proteins for ARGs **with the same rules that built the 126,938 curated ARGs of the ARGlobe catalog**. Every ARG found is then placed among those global ARGs: which biomes, countries and host genera carry the same or the closest variant, and how often it sits next to mobile genetic elements (MGEs). Optionally (`--mge`), the MGE markers around each ARG in your own contigs are reported.

Research use only. Every result is a sequence-based prediction.

## Table of Contents

- [Dependencies](#dependencies)
- [Installation](#installation)
  - [a) Create a conda environment](#a-create-a-conda-environment)
  - [b) Get arglobe_finder](#b-get-arglobe_finder)
  - [Windows users](#windows-users)
  - [Docker](#docker)
- [Usage](#usage)
  - [Overview](#overview)
  - [Getting the database](#getting-the-database)
  - [Search](#search)
  - [Examples](#examples)
- [How it works](#how-it-works)
  - [ARG rules](#arg-rules)
  - [Excluded hits](#excluded-hits)
  - [Placement among the global ARGs](#placement-among-the-global-args)
- [Output structure](#output-structure)
- [Reading the results](#reading-the-results)
- [Reference database](#reference-database)
- [License](#license)

## Dependencies

`arglobe_finder` is a set of bash scripts with one Python step (the report). It needs these executables on `PATH`:

- **[DIAMOND](https://github.com/bbuchfink/diamond) 2.1.17**: AMR, MGE and protein placement searches. The version is checked at start-up, because the reference database was built with it.
- **[MMseqs2](https://github.com/soedinglab/MMseqs2) 18.8cc5c**: nucleotide placement.
- **[Prodigal](https://github.com/hyattpd/Prodigal) 2.6.3**: gene calling.
- **[GNU parallel](https://www.gnu.org/software/parallel/)** and **gawk**.
- **Python 3.11+** with **pandas ≥ 2.2**.
- **curl** or **wget** (for `download-db` only), `tar`, `gzip`, `md5sum`.

All of them are installed by the conda environment below or are already in the Docker image.

## Installation

Two ways, with identical results: a conda environment (below; no Docker needed) or the [Docker](#docker) image.

### a) Create a conda environment

```bash
git clone https://github.com/alex-galaras/ARGlobe-query.git
cd ARGlobe-query
conda env create -f environment.yml
conda activate arglobe_finder
```

For the exact environment the tests were run in (linux-64), use the lock file instead:

```bash
conda create -n arglobe_finder --file conda-linux-64.lock
```

### b) Get arglobe_finder

Nothing to compile. Run it from the clone, or put it on your `PATH`:

```bash
export PATH="$PWD/bin:$PATH"
arglobe_finder --version
```

### Windows users

The dependencies are not available natively on Windows (bioconda supports Linux and macOS only). Install the [Windows Subsystem for Linux](https://learn.microsoft.com/en-us/windows/wsl/install) and follow the steps above inside it, or use Docker.

### Docker

The `Dockerfile` bundles `arglobe_finder` with all of its dependencies, from the exact conda lock. The reference database is **not** in the image (about 1.1 GB; see [Getting the database](#getting-the-database)): unpack it once into a directory on the host and mount it.

Build the image:

```bash
docker build -t arglobe_finder .
```

Unpack the database archive, then search (mount a host directory at `/data` for inputs and outputs):

```bash
docker run --rm -u "$(id -u):$(id -g)" -v "$(pwd)":/data arglobe_finder \
    download-db -o /data/arglobe_db --archive /data/arglobe_finder_db_2026-11-26.tar.gz

docker run --rm -u "$(id -u):$(id -g)" -v "$(pwd)":/data arglobe_finder search \
    -t genome -i /data/genome.fna -d /data/arglobe_db -o /data/results --mge -j 8
```

`-u "$(id -u):$(id -g)"` makes the output files yours rather than the container user's. A database mounted at `/db` is used without `-d`:

```bash
docker run --rm -u "$(id -u):$(id -g)" -v "$(pwd)":/data -v /path/to/arglobe_db:/db:ro \
    arglobe_finder search -t protein -i /data/proteins.faa -o /data/results
```

Running the image with no arguments shows the help (`docker run --rm arglobe_finder`). For Singularity/Apptainer, convert the image and bind the database at `/db`:

```bash
singularity build arglobe_finder.sif docker-daemon://arglobe_finder:latest
singularity run -B /path/to/arglobe_db:/db arglobe_finder.sif search -t genome -i genome.fna -o results
```

## Usage

### Overview

`arglobe_finder` is one command with two subcommands:

- `arglobe_finder search`: search FASTA files for ARGs and place them among the global ARGs.
- `arglobe_finder download-db`: check and unpack the reference database archive.

```
$ arglobe_finder -h
usage: arglobe_finder [-h] [-v] <subcommand> ...

arglobe_finder 0.2.0: find antibiotic resistance genes (ARGs) in genomes, MAGs,
metagenomes, genes or proteins with the rules of the ARGlobe catalog, and place every
ARG among the ARGlobe global ARGs.

Search a genome:
  arglobe_finder search -t genome -i genome.fna -d /path/to/database -o output_dir

Unpack the reference database (available from the authors on request):
  arglobe_finder download-db -o /path/to/database --archive arglobe_finder_db_<release>.tar.gz

subcommands:
  search       Search FASTA files for ARGs and place them among the global ARGs.
  download-db  Check and unpack the ARGlobe reference database archive.
```

### Getting the database

**The ARGlobe reference database is not public yet.** It will be released with the ARGlobe publication. Until then it is available on request: please contact the authors (for example by opening an [issue](../../issues) on this repository).

You will receive `arglobe_finder_db_2026-11-26.tar.gz` (~460 MB; MD5 `847f11ef51c619d8e9917612c9332b88`). Check and unpack it once (~1.1 GB unpacked):

```bash
arglobe_finder download-db -o /path/to/arglobe_db --archive arglobe_finder_db_2026-11-26.tar.gz
```

The archive's MD5 is checked, and every unpacked file is checked against the release's `MD5SUMS`. `arglobe_db/RELEASE` names the release. Once the database is public, `arglobe_finder download-db -o /path/to/arglobe_db` will download it directly; `--url URL` already downloads an archive from any location (add `--md5` to check it).

### Search

```bash
arglobe_finder search -t TYPE -i FASTA [-i FASTA ...] -d DB_DIR -o OUT_DIR [options]
```

Every FASTA file (`.gz` accepted) is one sample; repeat `-i` for more samples. `OUT_DIR` must not exist, or must be empty. `-d` can be left out when `ARGLOBE_DB` is set.

| `-t` | Input | Gene calling | `--mge` |
|---|---|---|---|
| `genome` | isolate genome or MAG (nucleotide) | Prodigal `-p single` per file (files < 20 kb fall back to `-p meta`, with a warning) | yes |
| `metagenome` | metagenome assembly | Prodigal `-p meta`, contigs split over the threads | yes |
| `protein` | protein FASTA | none | only with Prodigal-style headers (`>contig_N # start # end # strand # ...`) |
| `gene` | one nucleotide gene per record | best of 6 frames: a complete ORF wins, else the longest stop-free frame | no |

| Option | Default | Meaning |
|---|---|---|
| `-j`, `--threads N` | 8 | threads |
| `--mge` | off | MGE markers within ±5 kb of each ARG and the gene neighbourhood |
| `--keep-work` | off | keep intermediate files in `OUT_DIR/work` |
| `--min-identity PCT` | 70 | identity to the matched reference, at least PCT |
| `--min-coverage PCT` | 90 | sets both coverages below |
| `--min-query-cover PCT` | 90 | the alignment covers more than PCT of the query protein |
| `--min-subject-cover PCT` | 90 | ... and more than PCT of the reference protein |
| `--sensitivity MODE` | sensitive | DIAMOND mode: fast, default, mid-sensitive, sensitive, more-sensitive, very-sensitive, ultra-sensitive |
| `--evalue X` | 0.001 | DIAMOND maximum e-value |

The defaults are the ARGlobe catalog definition. With other thresholds, `curated` follows yours, `summary.json` records `"catalog_settings": false`, and the column `meets_catalog_definition` still says which hits would be ARGlobe ARGs under the defaults.

`MAX_INPUT_NT` (environment variable) caps the total nucleotides per job, for use behind a web service; the default `0` means no limit.

**Exit codes:** `0` done · `2` bad input or usage (the message on stderr starts with `ERROR:`, e.g. protein given as `genome`, an empty file, duplicate sequence names) · other non-zero = tool failure (see `OUT_DIR/logs/`).

**Runtime and memory:** a 2 Mb genome with `--mge` takes about 30–40 s on 1 thread and 10–15 s on 8 threads. Peak memory is about 0.6 GB.

### Examples

`examples/` holds seven public inputs and their expected results (`examples/expected/`):

| Example | Type | Input |
|---|---|---|
| Clinical isolate | `genome --mge` | *Campylobacter jejuni* 81-176, chromosome + pVir + pTet |
| Clinical plasmids | `genome --mge` | the 6 plasmids of *Klebsiella pneumoniae* HS11286 (ST11, KPC-2) |
| Environmental isolate | `genome --mge` | *Campylobacter coli* GCA_039518275.1 |
| MAG | `genome --mge` | *Streptococcus* MAG MGYG000001289 (MGnify) |
| Metagenome | `metagenome --mge` | the longest scaffolds of a sewage metagenome |
| Proteins | `protein` | KPC-2, NDM-1, IMP-4, CTX-M-15, MCR-1.1, APH(3'')-Ib + 4 housekeeping controls |
| Genes | `gene` | all 73 CDS of plasmid pOXA-48 (JN626286) |

Run them all and compare with the expected results:

```bash
bash examples/run_examples.sh /path/to/arglobe_db
```

or one at a time:

```bash
arglobe_finder search -t genome --mge -i examples/Kpneumoniae_HS11286_plasmids.fna -d /path/to/arglobe_db -o kpn_results
arglobe_finder search -t protein -i examples/selected_proteins.faa -d /path/to/arglobe_db -o protein_results
arglobe_finder search -t genome -i examples/MAG_MGYG000001289.fna -d /path/to/arglobe_db -o mag_lenient \
    --min-identity 50 --min-coverage 80 --sensitivity very-sensitive
```

In Docker the examples are at `/opt/arglobe_finder/examples/`.

#### Your own metagenome contigs, with ARGs down to 50 % identity

The default identity threshold (70 %) is the ARGlobe catalog definition. To also report more distant homologs of known resistance proteins, lower it with `--min-identity`:

```bash
arglobe_finder search -t metagenome -i contigs.fasta -d /path/to/arglobe_db -o results_id50 \
    --min-identity 50 --mge -j 8
```

or with Docker, from the folder that holds `contigs.fasta` and the unpacked `arglobe_db/`:

```bash
docker run --rm -u "$(id -u):$(id -g)" \
    -v "$PWD":/data -v "$PWD/arglobe_db":/db:ro \
    arglobe_finder search \
    -t metagenome -i /data/contigs.fasta -o /data/results_id50 \
    --min-identity 50 --mge -j 8
```

Coverage stays at the default (more than 90 % of both the query and the reference protein). In `results_id50/arg_hits.tsv`, the column `meets_catalog_definition` separates the two kinds of hit: `TRUE` for ARGs that pass the catalog's 70 % rule, `FALSE` for the additional 50–70 % homologs, whose resistance is less certain. On the sewage example (`examples/sewage_CAN_longest_scaffolds.fna`) this adds one ARG, a sul4 homolog at 50.3 % identity (`FALSE`), to the three catalog ARGs erm(B), msr(E) and mph(E) (`TRUE`). `summary.json` records the non-default setting (`"catalog_settings": false`).

## How it works

| Step | What |
|---|---|
| 1 | check the FASTA (nucleotide vs protein, empty files, duplicate names, line endings); gene calling with Prodigal, in parallel |
| 2 | DIAMOND blastp against the full AMR reference set (9,049 proteins): `--id 50 --query-cover 50 --subject-cover 50 --sensitive --max-target-seqs 1` |
| 3 | name the exact reference protein matched; family, mechanism, drug class and curation flag; the category of every hit |
| 4 | `--mge` only: MobileElementFinder and ICEberg markers within ±5 kb (identity ≥ 70, query coverage ≥ 80, subject coverage ≥ 50) |
| 5 | placement among the global ARGs |
| 6 | output tables and `summary.json` |

### ARG rules

A hit is a **curated** ARG when it has identity ≥ 70 % to its reference, covers more than 90 % of both the query and the reference protein, and the reference belongs to an identity-gated resistance mechanism (inactivation, target protection, target replacement, target alteration, efflux, or several of these). With the default thresholds, this is the definition of a global ARGlobe ARG.

DIAMOND keeps one hit per protein: the best-scoring reference. `reference_id` is that exact protein, and `reference_allele` names it (the NCBI AMRFinderPlus name where NCBI has one, otherwise ResFinder, then CARD; `reference_names_by_db` lists all of them, since the databases sometimes disagree). `allele_match = exact` means the query is identical to that reference over the full length of both. Gene family, mechanism and drug class come from the reference's 90 % identity cluster, as in the global catalog.

Resistance by point mutation (gyrA, parC, rpoB …) is not searched: acquired genes only.

### Excluded hits

Every other hit is reported in `excluded_hits.tsv` with the category that says what it is. Families that the catalog excludes are named after the reason, whatever their identity; hits on resistance families that miss a threshold are named after the threshold:

| `call` | What it is |
|---|---|
| `low_identity_homolog` | homolog of a resistance gene below the identity threshold |
| `partial_match` | identity fine, coverage too low: a fragment, contig edge, truncation or fusion |
| `multidrug_efflux_pump` | chromosomal broad-spectrum efflux (AcrAB, MdfA, EmrE, CmeABC) |
| `resistance_regulator` | regulators (SoxR, AdeRS, ParRS, H-NS, CmeR) |
| `biocide_resistance` | biocides and disinfectants (qac, TriABC), not antibiotics |
| `pathway_component` | one part of a multi-gene system (pmr/ugd, bacA/bcrC, vanJ) |
| `housekeeping_gene_variant` | resistant paralogs of housekeeping genes (rpoB): resistance needs point mutations |
| `shared_transport_component` | essential transport components (TolC, MsbA) |
| `intrinsic_core_gene` | families found in the core genome of their host species (macB, ArnT, RlmA(II)) |
| `permeability_gene` | porins (OmpK37, OmpA): resistance comes from their loss |
| `unannotated_reference` | reference without an assigned resistance mechanism |

The search runs against the full reference set, excluded families included, as the global catalog did: a protein whose best hit is an excluded family is reported as excluded rather than falling through to a weaker hit.

### Placement among the global ARGs

Each curated ARG is assigned to the finest level it reaches, and summarised over every global ARG in the matched cluster(s):

| Level | Meaning | Needs |
|---|---|---|
| `L100` | identical ORF (100 % nucleotide identity over ≥ 95 % of both) | complete ORF |
| `L99` | ≥ 99 % nucleotide identity over ≥ 95 % of both | complete ORF |
| `P100` | identical protein (100 % amino-acid identity over ≥ 95 % of both) | any input |
| `nearest_relative` | closest global ARG protein at ≥ 50 % identity and coverage: identity and family only, no distribution | any input |
| `no_global_relative` | nothing at ≥ 50 % | |

Global ARGs are named by their ARGlobe accession (`ARGL0052123`, stable across releases) and a name (`<gene_family>_<n>`, e.g. `blaTEM_412`).

## Output structure

`arglobe_finder search` writes everything into `-o`:

| File | One row per | Contents |
|---|---|---|
| **`arg_hits.tsv`** | curated ARG | the main results table (columns below) |
| **`excluded_hits.tsv`** | hit that is not a curated ARG | identifier, reference and family columns, with `call` and `call_definition` |
| `arg_global_distribution.tsv` | ARG × scope × dimension × value | where the same variant (`scope = variant`) and its gene family (`scope = family`) occur globally, for charts and maps |
| `arg_mge_markers.tsv` | ARG × MGE marker within ±5 kb | marker name, category, coordinates, distance, side and orientation (`--mge`) |
| `arg_neighbourhood.tsv` | ARG × gene within ±5 kb | gene-arrow maps; every gene with an AMR hit is labelled (`--mge`) |
| `sample_summary.tsv` | input file | per-sample counts |
| `summary.json` | run | parameters, tool versions, database release, warnings, totals |
| `logs/` | | step logs |

Missing values are empty cells. IDs are `sample|contig|gene` (`|` and spaces in sequence names become `_`). For `protein` and `gene` input, contig = gene = the sequence name.

Main columns of `arg_hits.tsv`:

| Column(s) | Meaning |
|---|---|
| `arg_id`, `sample_id`, `contig`, `gene`, `start`, `end`, `strand`, `partial` | identifiers and gene coordinates (`partial = 00`: complete ORF) |
| `gene_family`, `mechanism`, `amr_class`, `subclass` | family annotation and drug class (`UNSPECIFIED` where no database names a drug) |
| `reference_id`, `reference_allele`, `reference_names_by_db`, `reference_product`, `allele_match` | the exact reference protein matched |
| `pident`, `qcov`, `scov`, `evalue`, `bitscore` | the alignment to that reference |
| `meets_catalog_definition` | `TRUE` when the hit passes the catalog's own 70 / 90 / 90 |
| `curation_flag` | `intrinsic_species_trait` where CARD calls the family intrinsic to some species |
| `context_requirement`, `context_system`, `system_complete_on_contig` | families that confer resistance only with operon partners (e.g. the van cluster); a flag, never a filter |
| `placement_level`, `placement_clusters` | see [Placement](#placement-among-the-global-args) |
| `nearest_global_arg`, `nearest_global_arg_name`, `nearest_global_pident` | the closest global ARG |
| `global_n_args`, `global_n_datasets`, `global_n_studies` | global ARGs, datasets and studies that share the variant |
| `global_biomes`, `global_countries`, `global_continents`, `global_host_genera` | top 5 as `name (n)` |
| `global_pct_mge_within_5kb` | % of those global copies with an MGE marker within 5 kb (comparable to `has_mge_marker` from `--mge`) |
| `global_pct_plasmid`, `global_pct_mobile` | % of global copies on a plasmid / with any mobile context in the ARGlobe catalog |
| `global_n_who_pathogen_hosts`, `global_evidence_tiers` | global copies in a host on the WHO Bacterial Priority Pathogens List 2024, and their ARGlobe evidence tiers (I pathogen host + mobile, II pathogen host, III mobile, IV neither; a/b/c sub-levels) |
| `family_global_*` | the same, for the whole gene family |
| `contig_length`, `upstream_bp`, `downstream_bp`, `flank_complete` | `--mge`: contig sequence on each side of the ARG; is there ≥ 5 kb on both sides? |
| `mge_context`, `has_mge_marker`, `mge_upstream`, `mge_downstream`, `mge_min_distance_bp`, `mge_major_category`, `mge_name` | `--mge`: the MGE markers around the ARG |

## Reading the results

- **No plasmid or phage call is made on your data.** "MGE marker within 5 kb" is the only mobility evidence from your own contigs; `global_pct_plasmid` describes the global copies.
- **"no marker" does not mean chromosomal.** On short contigs, and on MAGs (which often lose plasmid contigs during binning), `flank_complete = FALSE` means the context could not be assessed.
- **Gene calls can differ from the catalog's.** Prodigal may choose another start codon than the catalog's gene calls; an ARG can then fall just below the 90 % coverage rule, or be placed at `P100` or `nearest_relative` instead of `L100`.
- Biome, country and host summaries say where a variant **is also found**, never where your gene came from.

## Reference database

Each database release contains:

- `amr/`: the AMR reference proteins (9,049, deduplicated at 100 % identity from the NCBI AMRFinderPlus Reference Gene Catalog, CARD and ResFinder), their names in each database, and the family, mechanism and drug-class annotation used by the catalog;
- `mge/`, `db/`: MobileElementFinder and ICEberg v2 marker proteins, and the DIAMOND/MMseqs2 databases;
- `global/`: the 126,938 global ARGs with their biome, geography, host, mobility and evidence-tier annotation, and their placement clusters (P100 46,462; L100 56,717; L99 33,105);
- `RELEASE`, `MD5SUMS`.

The source databases have their own terms of use; CARD, for example, is free for academic use and needs a licence for commercial use.

## License

`arglobe_finder` is released under the [GNU General Public License v3.0](LICENSE).
