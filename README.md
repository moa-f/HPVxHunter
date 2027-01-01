# HPVxHunter

## Overview
HPVxHunter is an open-source bioinformatics pipeline and web application engineered for Human Papillomavirus (HPV) sequence alignment, high-resolution taxonomic classification, and novel variant discovery. It implements an adaptive routing system to process curated reference databases and dynamic NCBI repositories, ensuring strict ICTV taxonomic compliance while capturing divergent sequences for downstream L1 analysis.

- **Web Application (routine batch screening, 50–100 sequences/run):** [URL à rajouter]
- **Command-Line & HPC Deployment:** Available via Docker, Conda, and Apptainer (see [Installation & Deployment](#installation--deployment)).

## Core Capabilities

- **Adaptive Database Routing:**
  - **PaVE (`--db pave`):** Executes sequential multithreaded VSEARCH alignments against official ICTV reference types (`pave_classic`) and uncurated or provisional isolates (`pave_non_official`). This segregation prevents unofficial entries from corrupting formal ICTV assignments while keeping circulating unratified isolates available for additional insights. Supports explicit database versioning (e.g., `--db pave_2026`).
  - **GenBank (`--db genbank`):** Aligns queries against local timestamped NCBI archives (supports explicit version selection, e.g., `--db genbank_2026-11-07`). The `--update_genbank` flag queries the NCBI Entrez API to download the latest sequences into a new timestamped archive when updates are available.
  - **Custom DB (`--db path/to/file.fasta`):** Accepts any user-provided FASTA file, automatically merged with `pave_classic` for single-step alignment of unpublished sequences (allowing research teams to track local putative novel types or variants while awaiting formal ICTV ratification and PaVE integration).

- **Precision Taxonomic Classification:**
  - Built-in input sanitization (7,000–10,000 bp length bounds, `{A, C, G, T, N}` alphabet, maximum 4 `'N'` bases per sequence) and sequence length-based false-positive QC.
  - Complete-genome identity cutoffs aligned with ICTV and PaVE guidelines: `≥99.5%` (same sub-lineage), `≥99.0%` and `<99.5%` (distinct sub-lineage within the same lineage), and `≥90.0%` and `<99.0%` (distinct lineage within the same type).
  - Direct lineage, sub-lineage, and IARC high-risk flagging in PaVE mode.
  - Two-step back-mapping in GenBank mode (identifies the best GenBank hit, then aligns it against `pave_classic` for official taxonomic annotation).

- **Nomenclature Standardization:** HPVxHunter preserves official PaVE taxonomic designations. When a genotype has established lineages but a non-subdivided root clade in the reference header (e.g., `HPV16-A`), it is standardized to `A1` (`A-1`) to ensure consistent downstream plotting. However, for genotypes represented by a single reference genome without established lineages or sub-lineages (e.g., `HPV25REF`), the pipeline retains the `REF` designation (`Lineage: REF`, `Sub-lineage: REF`, or `Hit PAVE match: HPV25REF` in GenBank mode) rather than forcing an `A1` label, avoiding the misleading implication that other lineages or sub-lineages have been identified for that type.

- **Decoupled Novelty Detection (Deep Analysis):**
  - **Primary Screening & Thresholds:** Sequences exhibiting `<90.0%` global whole-genome identity (`>10.0%` divergence) are assigned `ND` (Not Determined) across taxonomic columns in primary reports to prevent erroneous formal assignments, while still reporting the closest available database hit. Sequences with `<95.0%` global identity (`>5.0%` divergence) are proactively flagged as divergent candidates.
  - **L1 ORF Verification:** When `--deep_analysis` is enabled (PaVE mode), flagged sequences are routed to an integrated PuMA module that extracts the L1 open reading frame (ORF) and compares it against official PaVE L1 references (`DB_full_L1.fasta`). In strict compliance with ICTV criteria, candidates displaying `<90.0%` L1 nucleotide identity (`>10.0%` divergence) are confirmed as putative novel HPV types, whereas those with `≥90.0%` L1 identity (`≤10.0%` divergence) are assigned to their closest known type (e.g., HPV44), in a dedicated secondary report without altering primary analysis outputs.

---

## Output Interpretation & Key Columns

When running `HPVxHunter`, the output Excel report includes two critical columns designed to ensure robust quality control and taxonomic traceability:

- **`Length Difference`** *(All modes)*: Measures the absolute base-pair length difference (in bp) between the query sequence and its best database reference hit. This serves as an essential Quality Control (QC) filter: large length deviations (e.g., `>20–30 bp`) indicate potential sequencing indels, homopolymeric errors, or incomplete genome assemblies that can artificially depress global similarity scores, preventing false-positive novel lineage or variant calls.
- **`Hit PAVE match`** *(GenBank mode only)*: When aligning against GenBank archives, raw headers typically do not contain formal type, lineage, and sub-lineage annotations. To resolve this, `HPVxHunter` performs a two-step back-mapping: it identifies the best GenBank hit, and then aligns that reference sequence against the official PaVE database (`pave_classic`). The `Hit PAVE match` column displays this resulting official PaVE classification (`Type-Lineage-Sublineage`).
  - *How to read it:* While the `Similarity` and `Results` columns evaluate your query against its direct GenBank hit, the `Hit PAVE match` column reveals what that hit officially represents in the PaVE nomenclature framework (e.g., if your query matches an unannotated GenBank entry that `Hit PAVE match` resolves as `HPV72-A-ND`, it confirms a real, circulating sub-lineage not yet formalized in PaVE).

### Example Output & Case Scenarios (GenBank Mode)

| Sequence | Match | Type | Lineage | Sub-lineage | Similarity | Length Difference | Results | Hit PAVE match |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `Sample_345` | `MF288727.1` | Same type | Same lineage | Same sublineage | 99.9% | 0 | Perfect or near-perfect match | `HPV18-A-A5` |
| `Sample_512` | `OP712107.1` | Same type | Same lineage | Same sublineage | 99.8% | 2 | Perfect or near-perfect match | `HPV72-A-ND` |
| `Sample_809` | `KC470285.1` | Same type | Same lineage | Different sublineage | 99.2% | 48 | Close match - likely different sublineage | `HPV35-A-A1` |

- **Case 1 (`Sample_345` - Known sub-lineage):** The query matches GenBank entry `MF288727.1` with 99.9% identity and no length discrepancy (`0 bp`). Because `Hit PAVE match` confirms that `MF288727.1` corresponds to `HPV18-A-A5` in PaVE, `Sample_345` also belongs to the `HPV18-A-A5` sub-lineage.
- **Case 2 (`Sample_512` - Unassigned circulating sub-lineage):** The query is nearly identical (`99.8%`, `2 bp` difference) to GenBank isolate `OP712107.1`, meaning both sequences belong to the exact same sub-lineage. However, `Hit PAVE match` returns `HPV72-A-ND`, indicating that `OP712107.1` is not yet assigned to an official sub-lineage in PaVE. This tells the user that their sample belongs to a real, circulating HPV72 Lineage A variant already present in NCBI, even though it awaits formal PaVE sub-lineage assignment.
- **Case 3 (`Sample_809` - Sequencing / assembly artifact flagged by QC):** Based strictly on its `99.2%` similarity to `KC470285.1` (`Hit PAVE match`: `HPV35-A-A1`), the raw threshold flags `Sample_809` as `"Close match - likely different sublineage"`. However, the `Length Difference` column reveals a `48 bp` deviation, alerting the user that the depressed similarity score is likely driven by a technical deletion or incomplete genome assembly rather than true evolutionary divergence.

## Project Structure
```text
HPVxHunter/
├── core/
│   ├── analysis.py                  # Sanitization, VSEARCH parsing, classification, Excel reports
│   └── visualize.py                 # Taxonomic distribution plots (PaVE mode)
├── data/
│   ├── pave_classic_2026.fasta
│   ├── pave_non_official_2026.fasta
│   ├── genbank_YYYY-MM-DD.fasta     # Local timestamped NCBI archives (generated on demand)
│   ├── DB_full_L1.fasta             # PaVE L1 reference database for Deep Analysis
│   └── README.md
├── scripts/
│   └── puma/                        # PuMA module for L1 ORF extraction
├── test_data/
│   └── test.fasta                   # Sample dataset for validation (includes U31791.1)
├── results/
│   └── <run_name>/
│       ├── <run_name>.log           # Unified INFO/DEBUG execution log
│       ├── intermediates/           # Sanitized FASTA, raw TSVs, merged DB, PuMA files
│       └── reports/                 # Final Excel reports and PNG/PDF plots
├── main.py                          # Main pipeline entry point
├── Dockerfile
├── environment.yml                  # Conda environment specification
├── LICENSE                          # GNU General Public License v3.0
└── README.md
```

## Installation & Deployment

For users without command-line experience, HPVxHunter is freely accessible as an asynchronous web application at **[URL à rajouter]** (capped at 50–100 sequences per run). For local high-throughput execution or HPC clusters, choose one of the three options below.

### Option A: Docker Container (Recommended)
Using the pre-compiled Docker image eliminates local dependency management (Conda, VSEARCH, Python). Docker Engine must be installed and running on the host system.

```bash
docker pull fmoa/hpvxhunter:latest
```

### Option B: Local Conda Environment
For active development or local execution without containerization.

```bash
git clone [https://github.com/moa-f/HPVxHunter.git](https://github.com/moa-f/HPVxHunter.git)
cd HPVxHunter
conda env create -f environment.yml
conda activate HPVxHunter
```

### Option C: Apptainer / Singularity (HPC Environments)
For shared High-Performance Computing (HPC) clusters where Docker is unavailable, pull and convert the Docker Hub image directly into a `.sif` container:

```bash
apptainer pull hpvxhunter.sif docker://fmoa/hpvxhunter:latest
```

## Usage via Docker

Due to container isolation, host directories must be explicitly mounted via the `-v` flag to allow I/O operations for input sequences and output results.

### 1. Environment Validation (Test Run)
The image natively embeds the `test_data` directory. To validate the container runtime and pipeline integrity, run the following command. Only the `results` volume requires mounting for data persistence:

```bash
mkdir -p results

docker run --rm \
  -v "$(pwd)/results":/app/results \
  fmoa/hpvxhunter:latest \
  --db pave \
  --sample test_data/test.fasta \
  --run_name "validation_run"
```

> **Note:** Adding `--deep_analysis` on `test_data/test.fasta` reproduces the historical taxonomic validation described in the manuscript, reclassifying GenBank accession `U31791.1` (formerly designated HPV55) as a divergent lineage of HPV44 based on L1 identity (`>90.0%`).

### 2. Production Execution (Real Data)
Docker operates in an isolated file system. To allow the software to read your sequences, you must explicitly link a local directory to the container.

**Step 1:** Create a new directory named `input` in your current working location and place your FASTA file inside it (e.g., `clinical_01.fasta`).

**Step 2:** Run the pipeline using the following command. Modify `clinical_01.fasta` to match your actual file name, and adjust `clinical_cohort_A` for your desired output folder name.

```bash
mkdir -p input results

docker run --rm \
  -v "$(pwd)/input":/app/input \
  -v "$(pwd)/results":/app/results \
  fmoa/hpvxhunter:latest \
  --db pave \
  --sample /app/input/clinical_01.fasta \
  --run_name "clinical_cohort_A" \
  --deep_analysis
```

## Usage via Local Conda

If running directly on the host machine via the Conda environment, volume mounting is not required.

**1. Default Execution:**
```bash
python3 main.py --sample test_data/test.fasta --run_name "clinical_cohort_A"
```

**2. GenBank Execution with API Update:**
```bash
python3 main.py --db genbank --update_genbank --sample test_data/test.fasta
```

**3. Deep Analysis Execution (PaVE Mode):**
```bash
python3 main.py --db pave_2026 --sample test_data/test.fasta --deep_analysis
```

## Usage via Apptainer / Singularity (HPC)

Because `.sif` images execute as read-only SquashFS filesystems and inherit the host working directory, output directories must exist on the host and be explicitly bind-mounted with `-B`.

### 1. Environment Validation (Test Run)
```bash
mkdir -p results

apptainer run --cleanenv \
  -B "$(pwd)/results":/app/results \
  hpvxhunter.sif \
  --db pave \
  --sample /app/test_data/test.fasta \
  --run_name "validation_sif"
```

### 2. Production Execution (Real Data)
```bash
mkdir -p input results

apptainer run --cleanenv \
  -B "$(pwd)/input":/app/input \
  -B "$(pwd)/results":/app/results \
  hpvxhunter.sif \
  --db pave \
  --sample /app/input/clinical_01.fasta \
  --run_name "clinical_cohort_A" \
  --deep_analysis
```

> **Note on `--update_genbank` with `.sif`:** Because `/app/data` inside a `.sif` image is read-only, updating GenBank archives requires mounting a writable host `data/` directory (containing the PaVE reference files) via `-B "$(pwd)/data":/app/data`.

## Command-Line Arguments

| Argument | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--db` | String | `pave` | Reference database: `pave`, `pave_XXXX`, `genbank`, `genbank_YYYY-MM-DD`, or path to a custom `.fasta` file. |
| `--sample` | String | `test_data/test.fasta` | Input query sequences in FASTA format. |
| `--run_name` | String | Auto (`run_YYYYMMDD_HHMMSS`) | Session identifier. Outputs and logs are written to `results/<run_name>/`. |
| `--update_genbank` | Flag | `False` | Queries the NCBI Entrez API and writes a new timestamped archive (`data/genbank_YYYY-MM-DD.fasta`) if new sequences are detected. |
| `--deep_analysis` | Flag | `False` | Enables PuMA L1 ORF extraction and novel type confirmation (`<90.0%` L1 identity). Exclusive to PaVE mode. |
| `--plot` | String | `png` | Output format for taxonomic distribution plots (`png` or `pdf`). Exclusive to PaVE mode (requires `≥2` valid strains). |

## Acknowledgments & Citations
If you use HPVxHunter in your research, please ensure you also cite the foundational tools and databases it relies upon:
- **VSEARCH:** Rognes T, Flouri T, Nichols B, Quince C, Mahé F. (2016). VSEARCH: a versatile open source tool for metagenomics. *PeerJ*, 4, e2584.
- **PaVE (Papillomavirus Episteme):**
  - Van Doorslaer K, Li Z, Xirasagar S, Maes P, Kaminsky D, Liou D, Sun Q, Kaur R, Huyen Y, McBride AA. (2017). The Papillomavirus Episteme: a major update to the papillomavirus sequence database. *Nucleic Acids Res.*, 45(D1), D499–D506.
  - Dommer J, Sun Q, Kaur R, Huyen Y, McBride AA, Van Doorslaer K. (2024). PaVE 2.0: behind the scenes of the Papillomavirus Episteme. *J. Mol. Biol.*, 437, 168925.
- **PuMA:** Pace J, Youens-Clark K, Freeman C, Van Doorslaer K. (2020). PuMA: a papillomavirus genome annotation tool. *Virus Evol.*, 6(2), veaa068.

## License
HPVxHunter is released under the **GNU General Public License v3.0 (GPLv3)**. See the `LICENSE` file for details.
