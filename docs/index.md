# eccBench

**Simulation and benchmarking harness for extrachromosomal circular DNA
(eccDNA) detectors.**

eccBench (`eccbench`) exists to answer a single question rigorously:
*how well does an eccDNA detector actually perform?* It does so by generating
eccDNA data whose composition is known exactly, then scoring a detector's calls
against that known truth.

## Two halves of the tool

### 1. Simulation — make data with known ground truth

Starting from a reference genome, eccBench generates three biologically
motivated eccDNA classes:

| Class       | Code | Description                                            |
| ----------- | ---- | ------------------------------------------------------ |
| **Unique**  | U    | Maps to exactly one genomic locus.                     |
| **Multi**   | M    | Maps to several near-identical loci (repeats/paralogs).|
| **Chimeric**| C    | Composed of 2–5 fragments joined from different loci.  |

It then simulates sequencing reads from these molecules for three platforms:

- **Short-read (Illumina)** via ART
- **HiFi (PacBio)** via PBSIM2 sampling profiles
- **ONT (Nanopore)** via PBSIM2 HMM error models

Each simulation writes both the reads and machine-readable **ground-truth**
files (BED regions + per-read truth tables).

See the **[simulation guide](simulation-guide.md)** for the full detail.

### 2. Benchmarking — score a detector against the truth

Given a detector's output and the simulation truth, eccBench computes
**precision, recall, and F1** — overall and broken down by eccDNA type,
detection state, and size class. It understands the native output formats of
several popular detectors and can compare multiple tools at once.

See the **[benchmarking guide](benchmarking-guide.md)** for the matching rules
and metric definitions.

## Where to go next

- New here? Start with [Installation](installation.md) then the
  [Quick start](quickstart.md).
- Want to simulate data? Read the [Simulation guide](simulation-guide.md).
- Want to score a detector? Read the [Benchmarking guide](benchmarking-guide.md).
- Need option-by-option detail? See the [CLI reference](cli-reference.md).
- Something not working? Check the [FAQ](faq.md).

## Design notes

- The benchmarking core is **pure Python** — it needs no external tools, so you
  can score detector outputs anywhere.
- Read simulation and the detector wrappers **shell out** to established
  bioinformatics tools (ART, PBSIM2, minimap2, samtools, bwa, fastp,
  Circle-Map, CReSIL) that you install separately.
- eccDNA type, size distribution, and coverage are all configurable, so you can
  stress-test detectors across regimes (short vs. long eccDNA, low vs. high
  coverage, simple vs. chimeric).

## License

GNU General Public License v3.0 or later (GPL-3.0-or-later).
