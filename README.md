# eccBench

**Simulation and benchmarking harness for extrachromosomal circular DNA (eccDNA)
detectors.**

`eccBench` does two things:

1. **Simulates eccDNA with known ground truth** — it draws eccDNA regions
   (Unique, Multi-mapped, and Chimeric) from a reference genome and generates
   realistic sequencing reads for short-read (Illumina/ART), HiFi, and ONT
   platforms (PBSIM2), writing per-molecule truth tables alongside the reads.
2. **Benchmarks any eccDNA detector against that truth** — it parses the output
   of CircleSeeker, Circle-Map, CReSIL, ecc_finder, or any BED/CSV file and
   reports precision, recall, and F1 by eccDNA type, detection state, and size,
   for one tool or several tools side by side.

Because the ground truth is known exactly, the metrics are unambiguous — there
is no reliance on an imperfect "reference call set."

The command-line entry point is `eccbench`.

---

## Installation

```bash
git clone https://github.com/leoxqy/CircleSeeker.git
cd eccBench
pip install -e .
```

Python **3.9–3.12** is supported. The Python dependencies (pandas, numpy,
scipy, pysam, biopython, click, pyyaml, tqdm) install automatically.

### External tools (must be provided yourself)

Read simulation and the detector wrappers shell out to command-line tools that
are **not** pip-installable. Install them via conda/bioconda and make sure they
are on your `PATH`:

```bash
conda install -c bioconda minimap2 samtools bwa fastp art pbsim2 circle-map cresil
```

| Tool           | Used by                                   |
| -------------- | ----------------------------------------- |
| `minimap2`     | `sim-region` (classification), `cresil`   |
| `samtools`     | `circlemap`, `cresil`                     |
| `bwa`, `fastp` | `circlemap`                               |
| `art_illumina` | `sim-reads` / `simulate` (short reads)    |
| `pbsim`        | `sim-reads` / `simulate` (HiFi + ONT)     |
| `Circle-Map`   | `circlemap`                               |
| `cresil`       | `cresil`                                  |

Commands that need a tool check for it at runtime and fail with a clear message
if it is missing. The benchmarking commands (`benchmark`, `benchmark-compare`)
are pure Python and need **no** external tools.

---

## Quick start

```bash
# 1. Simulate 1000 unique eccDNA + reads (short-read, HiFi, ONT) at 30x
eccbench simulate -r hg38.fa -o sim_out/ -u 1000 --cov 30

# 2. Run your detector (example: Circle-Map on the simulated short reads)
eccbench circlemap \
    -1 sim_out/sim_ecc/sim_ecc.NGS.R1.fastq \
    -2 sim_out/sim_ecc/sim_ecc.NGS.R2.fastq \
    -r hg38.fa -o cm_out/ -s sim_ecc --auto-index

# 3. Benchmark the detector output against the simulation truth
eccbench benchmark \
    -r cm_out/circlemap/sim_ecc_circle.bed \
    --truth-dir sim_out/ \
    -o reports/ --prefix cm
```

See [`docs/quickstart.md`](docs/quickstart.md) for an end-to-end walkthrough.

---

## Commands

| Command             | Purpose                                                            |
| ------------------- | ----------------------------------------------------------------- |
| `simulate`          | One-command pipeline: regions + reads (multi-coverage/replicate). |
| `sim-region`        | Simulate eccDNA regions (U/M/C) from a reference genome.          |
| `sim-reads`         | Simulate NGS/HiFi/ONT reads from eccDNA molecules.               |
| `benchmark`         | Evaluate one detector against ground truth (P/R/F1).             |
| `benchmark-compare` | Compare several detectors against the same truth.               |
| `circlemap`         | Circle-Map detection pipeline (short reads).                    |
| `cresil`            | CReSIL detection pipeline (long reads).                         |
| `validate`          | Validate eccDNA candidates from amplicon sequencing.           |
| `find-repeats`      | Find terminal repeats at breakpoints (BLAST).                  |
| `saturation`        | Saturation curve by subsampling.                              |

Run `eccbench <command> --help` for the full option list, or see the
[CLI reference](docs/cli-reference.md).

---

## Documentation

Full documentation lives under [`docs/`](docs/) and is organized for
[MkDocs](https://www.mkdocs.org/):

- [Overview](docs/index.md)
- [Installation](docs/installation.md)
- [Quick start](docs/quickstart.md)
- **[Simulation guide](docs/simulation-guide.md)** — templates, PBSIM2 models,
  profiles, ground truth (the most detailed page)
- [Benchmarking guide](docs/benchmarking-guide.md) — overlap matching, metrics,
  multi-tool comparison, detector wrappers
- [CLI reference](docs/cli-reference.md)
- [FAQ](docs/faq.md)

---

## How benchmarking works (in one paragraph)

A detected eccDNA is a **true positive** when it overlaps a ground-truth eccDNA
of the same type by at least the overlap threshold (default **0.8**, i.e. 80%).
Overlap is measured as `intersection / min(detected_length, truth_length)`.
Chimeric eccDNA are matched at the segment level: every fragment must overlap a
distinct truth fragment on the same chromosome. From the TP/FP/FN counts the
tool computes precision, recall, and F1 overall and per eccDNA type / detection
state / length bin. Details and worked examples are in the
[benchmarking guide](docs/benchmarking-guide.md).

---

## Testing

```bash
pip install -e ".[dev]"
pytest -m "not network"     # unit tests, no external tools required
```

Tests that require external binaries are marked `network` and skipped by
default. See [CONTRIBUTING.md](CONTRIBUTING.md).

---

## Citation

If you use eccBench in your work, please cite the CircleSeeker software
paper (see the project [homepage](https://github.com/leoxqy/CircleSeeker)).

## License

GNU General Public License v3.0 or later (GPL-3.0-or-later). See
[LICENSE](LICENSE).
