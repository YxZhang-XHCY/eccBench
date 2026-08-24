# Quick start

This walkthrough simulates eccDNA data with known truth, runs a detector, and
scores it. It assumes you have installed the package and the external tools (see
[Installation](installation.md)) and have a reference genome FASTA (`hg38.fa`).

## Step 1 — Simulate eccDNA + reads

```bash
eccbench simulate -r hg38.fa -o sim_out/ -u 1000 --cov 30
```

This generates 1000 Unique eccDNA and simulates short-read, HiFi, and ONT reads
at 30× coverage. The output tree looks like:

```
sim_out/
├── region/                     # eccDNA regions + ground truth
│   ├── sim_ecc.all.bed         # all regions (8-column truth BED)
│   ├── sim_ecc.all.fa          # all eccDNA sequences
│   ├── sim_ecc.unique.bed      # UeccDNA truth   ← used by benchmark
│   ├── sim_ecc.multi.bed       # MeccDNA truth   ← used by benchmark
│   ├── sim_ecc.chimeric.bed    # CeccDNA truth   ← used by benchmark
│   └── sim_ecc.qc.log
├── rca/                        # rolling-circle-amplified molecule pool
└── sequencing/                 # simulated reads + per-read truth
    ├── sim_ecc.NGS.R1.fastq
    ├── sim_ecc.NGS.R2.fastq
    ├── sim_ecc.HiFi.fastq
    ├── sim_ecc.ONT.fastq
    ├── sim_ecc.NGS.truth.tsv
    ├── sim_ecc.HiFi.truth.tsv
    └── sim_ecc.ONT.truth.tsv
```

!!! tip "Preview before running"
    Add `--dry-run` to print the execution plan (counts, platforms, coverages)
    without generating anything.

### Variations

```bash
# Add multi-mapped and chimeric eccDNA
eccbench simulate -r hg38.fa -o sim_out/ -u 5000 -m 1000 -c 1000

# Several coverages in one run
eccbench simulate -r hg38.fa -o sim_out/ -u 5000 --cov 10 --cov 30 --cov 50

# Regions only, no reads
eccbench simulate -r hg38.fa -o sim_out/ -u 5000 --skip-readsim
```

## Step 2 — Run a detector

Run whatever detector you are evaluating. Two are wrapped for convenience.

**Short reads with Circle-Map:**

```bash
eccbench circlemap \
    -1 sim_out/sequencing/sim_ecc.NGS.R1.fastq \
    -2 sim_out/sequencing/sim_ecc.NGS.R2.fastq \
    -r hg38.fa -o cm_out/ -s sim_ecc --auto-index
# → cm_out/circlemap/sim_ecc_circle.bed
```

**Long reads with CReSIL:**

```bash
eccbench cresil \
    -i sim_out/sequencing/sim_ecc.HiFi.fastq \
    --mmi hg38.mmi -r hg38.fa -o cresil_out/
# → cresil_out/eccDNA_final.txt
```

You can equally run CircleSeeker, ecc_finder, or any other tool outside
eccbench — you only need its output file for the next step.

## Step 3 — Benchmark against the truth

Point `benchmark` at the detector output and the simulation's `region/`
directory (it auto-detects `*.unique.bed`, `*.multi.bed`, `*.chimeric.bed`):

```bash
eccbench benchmark \
    -r cm_out/circlemap/sim_ecc_circle.bed \
    --truth-dir sim_out/region/ \
    -o reports/ --prefix cm
```

By default the input `-r` is read as a CircleSeeker `merged_output.csv`. When
scoring a Circle-Map BED (as above), or another format, use `benchmark-compare`
which takes an explicit format tag:

```bash
eccbench benchmark-compare \
    --tool Circle-Map cm_out/circlemap/sim_ecc_circle.bed circlemap \
    --truth-dir sim_out/region/ \
    -o reports/
```

This prints a summary and writes `comparison_summary.csv`,
`comparison_by_size.csv`, `comparison_matrix.csv`, and
`comparison_report.txt`.

## Step 4 — Compare several detectors

```bash
eccbench benchmark-compare \
    --tool CircleSeeker cs_out/merged_output.csv circleseeker \
    --tool Circle-Map   cm_out/circlemap/sim_ecc_circle.bed circlemap \
    --tool CReSIL       cresil_out/eccDNA_final.txt cresil \
    --truth-dir sim_out/region/ \
    -o comparison/
```

## Next steps

- Understand every simulation knob: [Simulation guide](simulation-guide.md)
- Understand the scoring: [Benchmarking guide](benchmarking-guide.md)
- Every option for every command: [CLI reference](cli-reference.md)
