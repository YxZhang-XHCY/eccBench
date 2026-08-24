# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-08-24

First public release of **eccBench** (`eccbench`) — a simulation and
benchmarking harness for extrachromosomal circular DNA (eccDNA) detectors.

### Added

- **Simulation**
  - `sim-region` — simulate eccDNA regions (Unique / Multi-mapped / Chimeric)
    from a reference genome, classified with minimap2.
  - `sim-reads` — simulate NGS (ART), HiFi and ONT (PBSIM2) reads from eccDNA
    molecules, with per-molecule RCA amplification and ground-truth tables.
  - `simulate` — one-command pipeline combining region and read simulation,
    with multi-coverage and multi-replicate support and a `--dry-run` planner.
  - Bundled resources: PBSIM2 HMM error models (R94, R95, R103, P4C2, P5C3,
    P6C4), built-in HiFi/ONT sampling profiles, and template BED files.
- **Benchmarking**
  - `benchmark` — evaluate one detector against simulated ground truth,
    reporting precision / recall / F1 overall, by eccDNA type, by detection
    state, by length bin, and as a confusion matrix (text / JSON / CSV).
  - `benchmark-compare` — evaluate multiple detectors against the same truth
    and emit side-by-side comparison tables.
  - Format parsers for CircleSeeker, Circle-Map, CReSIL, ecc_finder, and
    generic BED / CSV outputs.
- **Detector wrappers**
  - `circlemap` — fastp → BWA → Circle-Map pipeline for short reads.
  - `cresil` — trim → identify → annotate pipeline for long reads.
  - `validate`, `find-repeats`, `saturation` — auxiliary analyses.
- **Project**
  - `pytest` test suite (140+ tests) covering metrics, evaluator, parsers,
    comparator, reporter, simulation config/resources, utilities, and the
    CLI — all runnable without external binaries. Tests requiring external
    tools are marked `network` and skipped by default.
  - GitHub Actions CI: ruff lint + pytest on Python 3.9–3.12.
  - Documentation set under `docs/` (installation, quickstart, CLI reference,
    simulation guide, benchmarking guide, FAQ).

### Notes

- External command-line tools are **not** pip-installable and must be provided
  on `PATH` (via conda/bioconda): `minimap2`, `samtools`, `bwa`, `fastp`,
  `art_illumina` (ART), `pbsim` (PBSIM2), `Circle-Map`, `cresil` (CReSIL).

[1.0.0]: https://github.com/YxZhang-XHCY/eccBench/releases/tag/v1.0.0
