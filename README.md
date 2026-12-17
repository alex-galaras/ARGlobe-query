# ARGlobe-query
Find antibiotic resistance genes (ARGs) in your sequences with the rules of the ARGlobe catalog, and see where the same variants occur worldwide.

`arglobe_finder` searches genomes, MAGs, metagenome assemblies, genes or proteins for ARGs **with the same rules that built the 126,938 curated ARGs of the ARGlobe catalog**. Every ARG found is then placed among those global ARGs: which biomes, countries and host genera carry the same or the closest variant, and how often it sits next to mobile genetic elements (MGEs). Optionally (`--mge`), the MGE markers around each ARG in your own contigs are reported. Optionally (`--tree`), each ARG is put in its ARGFAM90 family and placed on the family's phylogenetic tree.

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
- `--tree` only: **[MAFFT](https://mafft.cbrc.jp/alignment/software/)**, **[FastTree](http://www.microbesonline.org/fasttree/)**, **[EPA-ng](https://github.com/pierrebarbera/epa-ng)** and **[gappa](https://github.com/lczech/gappa)**.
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

For the exact environment the tests were run in (linux-64, including the `--tree` tools), use the lock file instead:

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

The `Dockerfile` bundles `arglobe_finder` with all of its dependencies, from the exact conda lock. The reference database is **not** in the image (about 1.1 GB; see [Getting the database](#getting-the-database)): unpack it once into a directory on the host and mount it. The small ARGFAM database (`argfam_db/`, ~85 MB) **is** in the image, so `--tree` and the ARGFAM columns work without mounting anything else.

Build the image:

```bash
docker build -t arglobe_finder .
```

Unpack the database archive, then search (mount a host directory at `/data` for inputs and outputs):

```bash
docker run --rm -u "$(id -u):$(id -g)" -v "$(pwd)":/data arglobe_finder \
    download-db -o /data/arglobe_db --archive /data/arglobe_finder_db_2026-12-16.tar.gz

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

`arglobe_finder` is one command with three subcommands:

- `arglobe_finder search`: search FASTA files for ARGs and place them among the global ARGs.
- `arglobe_finder download-db`: check and unpack the reference database archive.
- `arglobe_finder make-argfam-db`: build the small ARGFAM database that `search --tree` reads (already shipped as `argfam_db/`).

```
$ arglobe_finder -h
usage: arglobe_finder [-h] [-v] <subcommand> ...

arglobe_finder 0.3.1: find antibiotic resistance genes (ARGs) in genomes, MAGs,
metagenomes, genes or proteins with the rules of the ARGlobe catalog, and place every
ARG among the ARGlobe global ARGs.

Search a genome:
  arglobe_finder search -t genome -i genome.fna -d /path/to/database -o output_dir

Unpack the reference database (available from the authors on request):
  arglobe_finder download-db -o /path/to/database --archive arglobe_finder_db_<release>.tar.gz

subcommands:
  search       Search FASTA files for ARGs and place them among the global ARGs.
  download-db  Check and unpack the ARGlobe reference database archive.
  make-argfam-db  Build the small ARGFAM database that search --tree reads.
```

### Getting the database

**The ARGlobe reference database is not public yet.** It will be released with the ARGlobe publication. Until then it is available on request: please contact the authors (for example by opening an [issue](../../issues) on this repository).

You will receive `arglobe_finder_db_2026-12-16.tar.gz` (~470 MB; MD5 `71c857fcda7626f10883162aec05b777`). Check and unpack it once (~1.1 GB unpacked):

```bash
arglobe_finder download-db -o /path/to/arglobe_db --archive arglobe_finder_db_2026-12-16.tar.gz
```

The archive's MD5 is checked, and every unpacked file is checked against the release's `MD5SUMS`. `arglobe_db/RELEASE` names the release. Once the database is public, `arglobe_finder download-db -o /path/to/arglobe_db` will download it directly; `--url URL` already downloads an archive from any location (add `--md5` to check it).

#### The ARGFAM database

A second, small database holds the ARGFAM families (release `ARGFAM-2026-11-24-hier-m2`): every run reads it for the ARGFAM family of the matched global ARGs, and `--tree` for the family trees. It is shipped with the tool in `argfam_db/` (~85 MB) and used by default, so nothing needs to be downloaded. It holds:

| file | contents |
|---|---|
| `SEQUENCES.tsv` | the 47,661 distinct ARGFAM proteins with their ARGFAM90 / ARGFAM80 and a per-sequence summary (hits, samples, studies, top biome, genus, mobility, years) |
| `trees/<ARGFAM90>.nwk` | the 2,307 ARGFAM90 trees, pruned from the ARGFAM80 IQ-TREE trees, with SH-aLRT/UFBoot supports |
| `families/<ARGFAM80>/aln.trim.faa` | the 747 trimmed alignments IQ-TREE was run on |
| `families/<ARGFAM80>/iq.iqtree` | the IQ-TREE reports (model LG+G4 and its gamma shape) |
| `GLOBAL_ARGS.tsv` | every one of the 126,938 global ARGs (ARGlobe accession) with its ARGFAM90 / ARGFAM80, by identical protein sequence |
| `RELEASE` | the ARGFAM release label |

To rebuild it from the full ARGFAM database folder (the one with `SEQUENCES.tsv`, `trees/` and `families/`):

```bash
arglobe_finder make-argfam-db -i /path/to/ARGFAM_database -o argfam_db -g global_arg_proteins.faa
```

`-g` gives one protein per global ARG with its ARGlobe accession as the header; it writes `GLOBAL_ARGS.tsv` and stops if any global ARG has no identical ARGFAM sequence (the two then do not belong together).

Another copy can be given with `--argfam DIR` or `ARGFAM_DB`. ARGFAM IDs are valid only with their release label: never join them across releases.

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
| `--tree` | off | put every curated ARG in its ARGFAM90 family and build a family tree with the ARG inside (see [ARGFAM90 trees](#argfam90-trees)) |
| `--argfam DIR` | `$ARGFAM_DB`, else `argfam_db/` | the ARGFAM database folder for `--tree` (see [The ARGFAM database](#the-argfam-database-for---tree)) |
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
| Proteins | `protein --tree` | KPC-2, NDM-1, IMP-4, CTX-M-15, MCR-1.1, APH(3'')-Ib + 4 housekeeping controls |
| Genes | `gene` | all 73 CDS of plasmid pOXA-48 (JN626286) |

Run them all and compare with the expected results:

```bash
bash examples/run_examples.sh /path/to/arglobe_db
```

or one at a time:

```bash
arglobe_finder search -t genome --mge -i examples/Kpneumoniae_HS11286_plasmids.fna -d /path/to/arglobe_db -o kpn_results
arglobe_finder search -t protein -i examples/selected_proteins.faa -d /path/to/arglobe_db -o protein_results --tree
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
| 7 | `--tree` only: ARGFAM90 family of each curated ARG, and a family tree with the ARG inside |

### ARG rules

A hit is a **curated** ARG when it has identity ≥ 70 % to its reference, covers more than 90 % of both the query and the reference protein, and the reference belongs to an identity-gated resistance mechanism (inactivation, target protection, target replacement, target alteration, efflux, or several of these). With the default thresholds, this is the definition of a global ARGlobe ARG. Re-searched with `-t protein`, the catalog's 47,661 distinct ARG proteins come back as curated ARGs for 99.15 % of the 126,938 global ARGs; most of the others align just under the 90 % coverage rule and are reported as `partial_match`.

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

A protein identical to a global ARG protein always reaches `P100`, through an exact-sequence lookup as well as DIAMOND (proteins with runs of `X` never align at 100 %, not even to themselves; low-complexity masking is off for this search). Every member of every placement cluster meets its level's rule against the cluster's representative: the database build checks this and splits off members that do not.

### ARGFAM90 trees

With `--tree`, each curated ARG joins an ARGFAM90 family. A protein identical to an ARGFAM sequence joins that sequence's family. Otherwise it is searched (DIAMOND blastp, `--sensitive`, up to 50 targets) against all ARGFAM proteins (`SEQUENCES.tsv`) and joins the family of its best hit with ≥ 90 % identity that covers more than 90 % of both proteins: the rule that built the ARGFAM90 families. For every family that receives at least one ARG, all of the run's ARGs in that family go into one tree:

- **The family has an ARGFAM90 tree** (`trees/<ARGFAM90>.nwk`, 2,307 families): the ARGs are *placed* on that tree, which is not re-inferred. Each ARG is added with `mafft --add --keeplength` to the family's rows of the alignment IQ-TREE used (`families/<ARGFAM80>/aln.trim.faa`). EPA-ng then places it under the same model as the IQ-TREE run (LG+G4, with the gamma shape from `iq.iqtree`), and `gappa examine graft` attaches it at its best position. The IQ-TREE supports (SH-aLRT/UFBoot) are kept. `placement_lwr` is EPA-ng's confidence in that position (1 = certain). This takes a few seconds per family. A query identical to a family sequence that has identical or near-identical neighbours fits several zero-length branches equally well, so its `placement_lwr` can be low (0.2–0.5) although the position is right; read it together with the tree. A few ARGFAM90 trees lack some family members (dropped before IQ-TREE): `family_sequences` and `_tips.tsv` count only the sequences in the tree, and `tree_note` says how many are missing.
- **No ARGFAM90 tree** (fewer than 3 tips, or the ARGFAM80 was not treed): the family's proteins and the ARGs are aligned with MAFFT and a tree is built with FastTree (LG), if there are at least 3 sequences. Its supports are FastTree local supports, not UFBoot.

Family tips are named `s_<seq_md5>`, as in the ARGFAM trees. Your ARGs are named `QUERY_<arg_id>`. Trees are unrooted. MAFFT, FastTree, EPA-ng and gappa are needed only with `--tree` (`conda install -c bioconda mafft fasttree epa-ng gappa`).

Global ARGs are named by their ARGlobe accession (`ARGL0052123`, stable across releases) and a name (`<gene_family>_<n>`, e.g. `blaTEM_412`).

## Output structure

`arglobe_finder search` writes everything into `-o`:

| File | One row per | Contents |
|---|---|---|
| **`arg_hits.tsv`** | curated ARG | the main results table (columns below) |
| **`excluded_hits.tsv`** | hit that is not a curated ARG | identifier, reference and family columns, with `call` and `call_definition` |
| `arg_global_distribution.tsv` | ARG × scope × dimension × value | the full distributions behind the summary columns of `arg_hits.tsv` (which show the top 5): where the same variant (`scope = variant`) and its gene family (`scope = family`) occur globally, by biome (with the % of screened datasets), biome category, country, continent, host phylum / family / genus / species, mobile context, evidence tier, WHO pathogen tier, arg_ranker rank and Zhang et al. 2022 rank; for charts and maps |
| `arg_global_members.tsv` | ARG × matched global ARG | every global ARG behind the summaries (`relation` = L100, L99, P100, or `nearest_relative`): ARGlobe accession, dataset, study, biome, coordinates, host lineage, plasmid / virus / MGE calls, evidence tier and published ranks |
| `arg_class_summary.tsv` | input file × drug class | number of ARGs, exact reference alleles, gene families (with counts), mechanisms, ARGs identical to a global ARG, and (`--mge`) ARGs with an MGE marker |
| `arg_mge_markers.tsv` | ARG × MGE marker within ±5 kb | marker name, category, coordinates, distance, side and orientation (`--mge`) |
| `arg_neighbourhood.tsv` | ARG × gene within ±5 kb | gene-arrow maps; every gene with an AMR hit is labelled (`--mge`) |
| `sample_summary.tsv` | input file | per-sample counts |
| `arg_argfam90.tsv` | curated ARG | `--tree`: ARGFAM90 / ARGFAM80, closest ARGFAM sequence with identity and coverages, tree file, `tree_method` (`placement` or `de_novo`), `placement_lwr`, and why there is no tree when there is none (the ARGFAM `release` is printed with every row) |
| `trees/<ARGFAM90>.nwk`, `.aln.faa`, `.jplace`, `_tips.tsv` | ARGFAM90 with a query ARG | `--tree`: the tree, its alignment, the EPA-ng placement (placed families only), and tip metadata (query or family sequence; hits, samples, top biome, genus, mobility, years) |
| `summary.json` | run | parameters, tool versions, database release, warnings, totals; with `--tree` also the ARGFAM release, the MAFFT, FastTree, EPA-ng and gappa versions, and tree totals |
| `logs/` | | step logs |

Missing values are empty cells. IDs are `sample|contig|gene` (`|` and spaces in sequence names become `_`). For `protein` and `gene` input, contig = gene = the sequence name.

Main columns of `arg_hits.tsv`:

| Column(s) | Meaning |
|---|---|
| `arg_id`, `sample_id`, `contig`, `gene`, `start`, `end`, `strand`, `partial` | identifiers and gene coordinates (`partial = 00`: complete ORF) |
| `gene_family`, `mechanism`, `amr_class`, `subclass` | family annotation and drug class, in the 30-class ARGlobe vocabulary of the global ARGs (`UNSPECIFIED` where no database names a drug) |
| `amr_class_raw` | the drug class as the source database spells it (e.g. `Aminoglycoside`, `tetracycline antibiotic`) |
| `reference_id`, `reference_allele`, `reference_names_by_db`, `reference_product`, `allele_match` | the exact reference protein matched |
| `pident`, `qcov`, `scov`, `evalue`, `bitscore` | the alignment to that reference |
| `meets_catalog_definition` | `TRUE` when the hit passes the catalog's own 70 / 90 / 90 |
| `curation_flag` | `intrinsic_species_trait` where CARD calls the family intrinsic to some species |
| `context_requirement`, `context_system`, `system_complete_on_contig` | families that confer resistance only with operon partners (e.g. the van cluster); a flag, never a filter |
| `placement_level`, `placement_clusters` | see [Placement](#placement-among-the-global-args) |
| `nearest_global_arg`, `nearest_global_arg_name`, `nearest_global_pident` | the closest global ARG |
| `global_argfam90`, `global_argfam80`, `global_argfam90_counts` | ARGFAM family of the matched global ARGs (the nearest global ARG for `nearest_relative`): the most frequent ARGFAM90, its ARGFAM80, and the count of each ARGFAM90 (`ARGFAM90_000579 31`). The ARGFAM release is in `summary.json` |
| `global_n_args`, `global_n_datasets`, `global_n_studies` | global ARGs, datasets and studies that share the variant |
| `global_biomes`, `global_countries`, `global_continents`, `global_host_genera` | top 5 as `name (n)` |
| `global_pct_mge_within_5kb` | % of those global copies with an MGE marker within 5 kb (comparable to `has_mge_marker` from `--mge`) |
| `global_pct_plasmid`, `global_pct_mobile` | % of global copies on a plasmid / with any mobile context in the ARGlobe catalog |
| `global_n_who_pathogen_hosts`, `global_evidence_tiers` | global copies in a host on the WHO Bacterial Priority Pathogens List 2024, and their ARGlobe evidence tiers (I pathogen host + mobile, II pathogen host, III mobile, IV neither; a/b/c sub-levels) |
| `global_arg_ranker`, `global_arg_ranker_counts` | arg_ranker rank (Zhang A.-N. et al. 2021) of the matched global ARGs: the most frequent value (`Rank I` highest … `Rank IV`, `Not assessed` where arg_ranker gives the reference no rank, `No arg_ranker match`), and the count of each (`Rank I 31; Not assessed 2`). Each global ARG was ranked by its best SARG hit at ≥ 90 % identity and ≥ 80 % query cover |
| `global_zhang2022`, `global_zhang2022_counts`, `global_zhang2022_aro` | Zhang et al. 2022 risk-index quartile (`Q1` highest … `Q4`, `RI=0`) of the matched global ARGs: the most frequent value, the count of each, and the ARO term scored. Each global ARG was scored by its best CARD 3.1.0 hit at ≥ 90 % identity and ≥ 80 % query cover, through that hit's ARO accession |
| `zhang2022_allele_match` | whether that ARO term is this ARG's allele: `identical protein` (L100, P100, same allele name), `same allele name` (L99, nearest relative), or `relative's allele` (another allele name at any level: Zhang et al. 2022 score alleles, so the value may not apply; for example an identical KPC-2 is scored as KPC-1, because Zhang et al. 2022 give no KPC-2 score) |
| `family_global_*` | the same, for the whole gene family |
| `contig_length`, `upstream_bp`, `downstream_bp`, `flank_complete` | `--mge`: contig sequence on each side of the ARG; is there ≥ 5 kb on both sides? |
| `mge_context`, `has_mge_marker`, `mge_upstream`, `mge_downstream`, `mge_min_distance_bp`, `mge_major_category`, `mge_name` | `--mge`: the MGE markers around the ARG |

## Reading the results

- **No plasmid or phage call is made on your data.** "MGE marker within 5 kb" is the only mobility evidence from your own contigs; `global_pct_plasmid` describes the global copies.
- **"no marker" does not mean chromosomal.** On short contigs, and on MAGs (which often lose plasmid contigs during binning), `flank_complete = FALSE` means the context could not be assessed.
- **Gene calls can differ from the catalog's.** Prodigal may choose another start codon than the catalog's gene calls; an ARG can then fall just below the 90 % coverage rule, or be placed at `P100` or `nearest_relative` instead of `L100`.
- Biome, country and host summaries say where a variant **is also found**, never where your gene came from.
- `global_argfam90` is the family of the matched global ARGs; `--tree` gives the family of your own protein (`arg_argfam90.tsv`). They differ for a `nearest_relative` placement, and can differ when a global ARG's catalog protein (its original gene call) is shorter or longer than its CDS: the nucleotide match is then closer than the protein one.
- The risk ranks are those of the **matched global ARGs**, from published schemes; for a `nearest_relative` placement they are the relative's. Read `global_zhang2022` with `zhang2022_allele_match`: a `relative's allele` value scores another allele (for example, plasmid OXA-48 whose ≥ 99 % global matches are *Shewanella* OXA-252, scored `RI=0`).

## Reference database

Each database release contains:

- `amr/`: the AMR reference proteins (9,049, deduplicated at 100 % identity from the NCBI AMRFinderPlus Reference Gene Catalog, CARD and ResFinder), their names in each database, and the family, mechanism and drug-class annotation used by the catalog;
- `mge/`, `db/`: MobileElementFinder and ICEberg v2 marker proteins, and the DIAMOND/MMseqs2 databases;
- `global/`: the 126,938 global ARGs with their biome, geography, host, mobility, evidence-tier annotation and published risk ranks (arg_ranker, Zhang et al. 2022), their placement clusters (P100 46,469; L100 56,813; L99 33,945) and the exact-sequence P100 lookup;
- `RELEASE`, `MD5SUMS`.

The ARGFAM database used by `--tree` is separate; see [The ARGFAM database](#the-argfam-database-for---tree).

The source databases have their own terms of use; CARD, for example, is free for academic use and needs a licence for commercial use. The risk ranks come from arg_ranker 3.7.2 (Zhang A.-N. et al. 2021, *Nat Commun* 12:4765; MIT licence) and Zhang Z. et al. 2022 (*Nat Commun* 13:1553, Supplementary Data 10); cite them when you use these columns.

## License

`arglobe_finder` is released under the [GNU General Public License v3.0](LICENSE).
