# Installation

eccBench has two dependency layers: **Python packages** (installed
automatically) and **external command-line tools** (which you must provide).

## 1. Install the Python package

```bash
git clone https://github.com/leoxqy/CircleSeeker.git
cd eccBench
pip install -e .
```

This installs the `eccbench` command and the Python runtime dependencies:

| Package    | Minimum version |
| ---------- | --------------- |
| pandas     | 1.3.0           |
| numpy      | 1.20.0          |
| scipy      | 1.7.0           |
| pysam      | 0.17.0          |
| tqdm       | 4.60.0          |
| biopython  | 1.79            |
| click      | 8.0.0           |
| pyyaml     | 6.0             |

**Supported Python versions:** 3.9, 3.10, 3.11, 3.12.

Verify the install:

```bash
eccbench --version
eccbench --help
```

### Development install

For running the test suite and the linter:

```bash
pip install -e ".[dev]"
```

The `dev` extra adds `ruff`, `pytest`, `pytest-cov`, `black`, `isort`, `mypy`.

## 2. Install the external tools

The read simulators and detector wrappers call external binaries. These are
**not** on PyPI — install them with conda/bioconda:

```bash
conda install -c bioconda \
    minimap2 samtools bwa fastp \
    art pbsim2 \
    circle-map cresil
```

### What each tool is for

| Tool           | Provides                        | Needed by                                |
| -------------- | ------------------------------- | ---------------------------------------- |
| `minimap2`     | long-read alignment             | `sim-region`, `cresil`                   |
| `samtools`     | BAM/FASTA indexing & sorting    | `circlemap`, `cresil`                    |
| `bwa`          | short-read alignment            | `circlemap`                              |
| `fastp`        | read QC / trimming              | `circlemap` (unless `--skip-fastp`)      |
| `art_illumina` | Illumina read simulation        | `sim-reads`, `simulate` (short reads)    |
| `pbsim`        | HiFi + ONT read simulation      | `sim-reads`, `simulate` (long reads)     |
| `Circle-Map`   | short-read eccDNA detection     | `circlemap`                              |
| `cresil`       | long-read eccDNA detection      | `cresil`                                 |

!!! note "You only need the tools for the commands you run"
    The benchmarking commands (`benchmark`, `benchmark-compare`) are pure
    Python and require **none** of the tools above. If you already have
    detector outputs, you can score them without installing anything extra.

### PBSIM version requirement

ONT simulation uses PBSIM2's `--hmm_model` interface. eccBench detects
at runtime whether the installed `pbsim` supports `--hmm_model`; if not, ONT
simulation is skipped with a warning. Install `pbsim2` from bioconda to get a
compatible build.

## 3. Bundled resources (no action needed)

The package ships the data files that read simulation needs, so you do not have
to download error models or profiles separately:

- **PBSIM2 HMM models** (`resource/pbsim2/*.model`): `R94`, `R95`, `R103`,
  `P4C2`, `P5C3`, `P6C4`
- **Sampling profiles** (`resource/profiles/*.stats`): a built-in HiFi profile
  (`HeLa_HiFi_2k`) and an ONT profile (`R9_PromethION_2k`)
- **Template BED files** (`resource/template/*.bed`) describing empirical eccDNA
  size/structure distributions

These are installed as package data and located automatically.

## Troubleshooting

- **`art_illumina: command not found`** — the tool is not on your `PATH`.
  Activate the conda environment where you installed it.
- **macOS + conda `art_illumina` fails to find `libcblas.3.dylib`** — the
  simulator sets up the library path automatically; if it still fails, ensure
  ART was installed from bioconda into the active environment.
- **ONT simulation is skipped** — your `pbsim` does not support `--hmm_model`.
  Install `pbsim2`.

Continue to the [Quick start](quickstart.md).
