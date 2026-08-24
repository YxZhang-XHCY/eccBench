# Benchmarking guide

This page explains how eccBench scores a detector against ground truth:
the matching rule, the metrics, the per-category breakdowns, and how to compare
several detectors. The benchmarking core is pure Python and needs no external
tools.

Two commands:

| Command             | Use it to…                                        |
| ------------------- | ------------------------------------------------- |
| `benchmark`         | Score **one** detector against the truth.         |
| `benchmark-compare` | Score **several** detectors against the same truth.|

---

## 1. Inputs

### Ground truth

The ground truth is the set of `*.unique.bed`, `*.multi.bed`, `*.chimeric.bed`
files produced by `sim-region` / `simulate` (8-column truth BED; see the
[simulation guide](simulation-guide.md)). Provide them either as a directory:

```bash
--truth-dir sim_out/region/          # auto-detects *.unique/*.multi/*.chimeric
```

or individually:

```bash
--truth-unique sim.unique.bed --truth-multi sim.multi.bed --truth-chimeric sim.chimeric.bed
```

At least one truth source is required.

### Detector output

`benchmark` reads the detector result given with `-r`. By default it expects a
**CircleSeeker `merged_output.csv`**. For other formats, use `benchmark-compare`,
which takes an explicit format tag per tool. Supported formats:

| Format tag     | Detector / file                                   |
| -------------- | ------------------------------------------------- |
| `circleseeker` | CircleSeeker `merged_output.csv`                  |
| `circlemap`    | Circle-Map BED                                    |
| `cresil`       | CReSIL `eccDNA_final.txt`                         |
| `eccfinder`    | ecc_finder BED                                    |
| `bed`          | Generic BED (`chrom start end [...]`)            |
| `csv`          | Generic CSV with chr/start/end columns           |

All formats are normalized internally to a common schema
(`eccDNA_id, Regions, eccDNA_type, State, Length`), so scoring is identical
regardless of the source tool.

---

## 2. The matching rule

A detected eccDNA is counted as a **true positive (TP)** when it matches a
ground-truth eccDNA **of the same type** with overlap at or above the threshold.

### Overlap ratio

Overlap is measured as:

```
overlap_ratio = intersection_length / min(detected_length, truth_length)
```

The **default threshold is 0.8** (80%), settable with `--overlap`.

!!! important "This is a min-based (containment-tolerant) ratio, not a symmetric reciprocal overlap"
    The denominator is the length of the **shorter** interval. Consequently a
    detected interval fully contained within a larger truth interval (or vice
    versa) scores **1.0**. Worked examples at threshold 0.8:

    | Detected      | Truth          | Intersection | min length | ratio | Match? |
    | ------------- | -------------- | ------------ | ---------- | ----- | ------ |
    | 1000–2000     | 1000–2000      | 1000         | 1000       | 1.00  | ✅     |
    | 1000–1900     | 1000–2000      | 900          | 900        | 1.00  | ✅     |
    | 1000–1950     | 1000–2000      | 950          | 950        | 1.00  | ✅     |
    | 1800–2300     | 1000–2000      | 200          | 500        | 0.40  | ❌     |

    If your evaluation needs strict reciprocal overlap (intersection over
    *union*, or over the *max* length), note that this tool uses the min-based
    definition above.

### Chimeric matching

Chimeric (C) eccDNA are matched at the **segment level**. A detected chimeric
call matches a truth chimeric eccDNA when its fragments can be paired
one-to-one with the truth fragments (order-independent), each pair overlapping
on the same chromosome above the threshold. The matcher tolerates a difference
of at most one segment between the two fragment sets; a full match requires
every fragment of the smaller set to be matched. Chimeric results also record
**inter-** vs **intra-chromosomal** precision/recall separately, and a
**segment accuracy** (fraction of truth fragments recovered).

---

## 3. Metrics

From the TP / FP / FN counts:

```
precision = TP / (TP + FP) = TP / detected_count
recall    = TP / (TP + FN) = TP / truth_count
F1        = 2 · precision · recall / (precision + recall)
```

- **True positive (TP):** a detection that matches a truth eccDNA.
- **False positive (FP):** a detection with no matching truth.
- **False negative (FN):** a truth eccDNA with no matching detection.

All ratios are guarded so that empty denominators yield 0 rather than an error.

### Breakdowns

Every metric is reported overall **and** sliced along three axes:

| Axis            | Categories                                                   |
| --------------- | ----------------------------------------------------------- |
| **eccDNA type** | `UeccDNA`, `MeccDNA`, `CeccDNA`                              |
| **Detection state** | `Confirmed`, `Inferred`                                 |
| **Length bin**  | `<500bp`, `500bp-1kb`, `1kb-5kb`, `5kb-50kb`, `>50kb`       |

The type breakdown answers "does the detector handle chimeric circles as well as
unique ones?"; the length bins answer "does recall fall off for very small or
very large eccDNA?"; the state breakdown reflects each detector's own confidence
labels. A **confusion matrix** over the three types is also produced.

---

## 4. `benchmark` — scoring one detector

```bash
eccbench benchmark \
    -r cs_out/merged_output.csv \
    --truth-dir sim_out/region/ \
    -o reports/ --prefix cs \
    --overlap 0.8 --format all
```

Options:

| Option        | Default   | Meaning                                     |
| ------------- | --------- | ------------------------------------------- |
| `-r/--result` | (req.)    | Detector result (CircleSeeker CSV).         |
| `--truth-dir` | —         | Directory of truth BEDs (auto-detected).    |
| `--truth-unique/multi/chimeric` | — | Individual truth BEDs.          |
| `-o/--output` | cwd       | Output directory for reports.               |
| `--prefix`    | benchmark | Output filename prefix.                     |
| `--overlap`   | 0.8       | Overlap threshold for a match.              |
| `--format`    | all       | `text`, `json`, `csv`, or `all`.            |

With `--format all` and `--prefix cs`, you get `cs_report.txt` (human-readable),
`cs_report.json` (machine-readable, full breakdowns), and `cs_summary.csv`
(tabular summary).

---

## 5. `benchmark-compare` — comparing detectors

`benchmark-compare` scores multiple tools against the same truth and emits
side-by-side tables. Each `--tool` takes three values: a display name, the file,
and the format tag.

```bash
eccbench benchmark-compare \
    --tool CircleSeeker cs_out/merged_output.csv circleseeker \
    --tool Circle-Map   cm_out/sim_ecc_circle.bed circlemap \
    --tool CReSIL       cresil_out/eccDNA_final.txt cresil \
    --truth-dir sim_out/region/ \
    -o comparison/ --overlap 0.8
```

Options:

| Option        | Default              | Meaning                                |
| ------------- | -------------------- | -------------------------------------- |
| `--tool`      | (≥1 required)        | `NAME FILE FORMAT`, repeatable.        |
| `--truth-dir` | —                    | Directory of truth BEDs.               |
| `--truth-unique/multi/chimeric` | —  | Individual truth BEDs.                 |
| `-o/--output` | benchmark_comparison | Output directory.                      |
| `--overlap`   | 0.8                  | Overlap threshold.                     |

Outputs written to the output directory:

| File                     | Contents                                           |
| ------------------------ | -------------------------------------------------- |
| `comparison_summary.csv` | Overall P/R/F1 per tool.                            |
| `comparison_by_size.csv` | Recall per length bin per tool.                     |
| `comparison_matrix.csv`  | Metric matrix (tools × metrics).                    |
| `comparison_report.txt`  | Human-readable side-by-side report.                 |

---

## 6. Detector wrappers

To produce detector outputs from within eccbench, two detectors are wrapped.
Both require their external binaries (see [Installation](installation.md)).

### `circlemap` — Circle-Map (short reads)

```bash
eccbench circlemap \
    -1 reads.R1.fastq -2 reads.R2.fastq \
    -r hg38.fa -o cm_out/ -s sample --auto-index
```

Pipeline: fastp (QC) → BWA (align) → samtools (sort) → Circle-Map
(discordant-read extraction → realignment). Notes:

- The reference must be **uncompressed** (`.gz` is rejected).
- `--auto-index` builds the BWA index if absent; otherwise a prebuilt index
  (`.amb/.ann/.bwt/.pac/.sa`) is expected next to the reference.
- `--skip-fastp` skips QC; `--min-mapq` filters alignments; intermediates are
  kept by default (`--cleanup-intermediate` to remove).
- Output: `<sample>_circle.bed`, scored with format tag `circlemap`.

### `cresil` — CReSIL (long reads)

```bash
eccbench cresil -i reads.fastq --mmi hg38.mmi -r hg38.fa -o cresil_out/
```

Pipeline: `cresil trim` → `cresil identify` (→ `eccDNA_final.txt`) → optional
`cresil annotate`. Annotation runs only if **all** of `--rmsk`, `--cpg`, and
`--gene` are supplied. Output `eccDNA_final.txt` is scored with format tag
`cresil`.

Any other detector (CircleSeeker, ecc_finder, FLED, …) can be run outside
eccbench; you only need its output file to score it.

---

## 7. Interpreting results

- **High precision, low recall** — the detector is conservative: what it calls is
  usually real, but it misses many circles. Check the length-bin breakdown; recall
  often collapses at the size extremes.
- **Low precision, high recall** — the detector over-calls. Inspect the confusion
  matrix and the false-positive list.
- **Type-specific gaps** — many detectors handle Unique eccDNA well but struggle
  with Multi (repeat-mapping ambiguity) or Chimeric (junction reconstruction).
  The per-type metrics and chimeric segment accuracy expose this directly.
- **Threshold sensitivity** — re-run with a stricter `--overlap` (e.g. 0.9) to see
  how much matching depends on loose boundaries.

See the [FAQ](faq.md) for common questions.
