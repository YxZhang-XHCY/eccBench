# Simulation guide

This is the most detailed page in the documentation. It explains how
eccBench builds eccDNA data with **exactly known ground truth** — from
drawing eccDNA regions off a reference genome, to generating platform-realistic
reads, to the truth tables you later score against.

There are three simulation commands:

| Command      | What it does                                                    |
| ------------ | -------------------------------------------------------------- |
| `sim-region` | Draw eccDNA regions (U/M/C) from a genome → BED + FASTA truth. |
| `sim-reads`  | Generate reads (NGS/HiFi/ONT) from eccDNA molecules.          |
| `simulate`   | Run both in one pipeline, with multi-coverage/replicate.      |

For most users, `simulate` is the entry point; `sim-region` and `sim-reads`
exist for when you want to run the two halves independently.

---

## 1. eccDNA classes and ground truth

Every simulated eccDNA belongs to one of three classes:

| Class        | Code | Definition                                                    |
| ------------ | ---- | ------------------------------------------------------------ |
| **Unique**   | `U`  | Single genomic origin; maps to one locus.                    |
| **Multi**    | `M`  | Maps to several near-identical loci (segmental dups, repeats).|
| **Chimeric** | `C`  | 2–5 fragments joined from different loci (or distant loci on the same chromosome). |

### The truth BED format

`sim-region` writes one BED file per class (`*.unique.bed`, `*.multi.bed`,
`*.chimeric.bed`) plus a combined `*.all.bed`. Each is a **tab-delimited,
8-column** file with a `#`-prefixed header:

```
#chrom  start   end     name    length  strand  type    fragments
chr1    1000    2000    U_1     1000    +       U       .
chr7    55000   56500   M_1     1500    +       M       .
chr3    100     300     C_1     500     +       C       chr3:100-300;chr8:900-1200
```

| Column       | Meaning                                                        |
| ------------ | ------------------------------------------------------------- |
| `chrom`      | Chromosome of the (first) fragment.                          |
| `start`/`end`| 0-based half-open coordinates.                               |
| `name`       | Unique region ID (the ground-truth identifier).             |
| `length`     | Total eccDNA length in bp.                                   |
| `strand`     | `+`/`-`.                                                     |
| `type`       | `U`, `M`, or `C`.                                            |
| `fragments`  | For chimeric: `;`-joined `chr:start-end` per fragment; `.` otherwise. |

This is exactly the layout the benchmarking step reads (see the
[benchmarking guide](benchmarking-guide.md)). The corresponding FASTA
(`*.all.fa`) carries the same region IDs in its headers, with fragment
coordinates and length annotated.

### Auxiliary outputs

- `*.qc.log` — a human-readable QC report (per-chromosome counts, length-bin
  distribution).
- `*.lengths.tsv` — one row per region with length, log10 length, type,
  component, chromosome, and fragment/hit counts.
- `*.multi_hits.tsv` — for MeccDNA, the additional genomic loci each region maps
  to (with identity/coverage from the minimap2 classification).

---

## 2. `sim-region` — simulating eccDNA regions

```bash
eccbench sim-region -r hg38.fa -o sim_ecc -d region_out/ -u 1000 -m 200 -c 200
```

`-u/-m/-c` set the number of Unique / Multi / Chimeric regions. At least one
must be > 0.

### How regions are placed and classified

1. **Candidate generation.** More candidates than requested are drawn
   (`--multiplier-u`, default 2×, for U; `--multiplier-m`, default 10×, for M),
   because some candidates are discarded during classification.
2. **Length sampling.** Lengths follow a **lognormal** body with a heavy
   **log-uniform tail** to reproduce the observed eccDNA size spectrum (many
   small circles, a long tail of large ones). The knobs:

   | Option              | Default | Meaning                                          |
   | ------------------- | ------- | ------------------------------------------------ |
   | `--mode`            | 400.0   | Peak (mode) of the lognormal body, in bp.        |
   | `--sigma`           | 0.8     | Lognormal shape (spread).                         |
   | `--tail-weight`     | 0.05    | Probability a length is drawn from the tail.      |
   | `--tail-min`        | 5000    | Tail lower bound (bp).                            |
   | `--tail-max`        | 500000  | Tail upper bound (bp).                            |
   | `--min-length`      | 100     | Hard minimum length.                              |
   | `--max-length`      | 500000  | Hard maximum length.                             |
   | `--max-length-multi`| 10000   | Max length for Multi regions.                    |

3. **Classification with minimap2.** Each candidate sequence is aligned back to
   the genome. A region is accepted as **U** if it maps uniquely at high
   identity/coverage; as **M** if it maps to multiple loci above the
   multi-coverage threshold; otherwise it is discarded or handled per
   `--no-hit-policy`. The thresholds:

   | Option                 | Default | Meaning                                    |
   | ---------------------- | ------- | ------------------------------------------ |
   | `--identity`           | 99.0    | Minimum alignment identity (%).            |
   | `--min-coverage`       | 90.0    | Minimum query coverage (%) for U.          |
   | `--length-consistency` | 99.0    | Alignment length vs. region length (%).    |
   | `--multi-coverage`     | 95.0    | Coverage (%) required at each M locus.      |
   | `--max-secondary`      | 50      | Max secondary alignments considered.       |
   | `--no-hit-policy`      | skip    | `skip` (discard) or `unique` (keep as U).  |
   | `--minimap-preset-short` / `--minimap-preset-long` | map-hifi | minimap2 presets for short/long candidates. |

   Long candidates can be split for alignment via `--split-by-length` /
   `--split-length` (default 10000).

4. **Reproducibility.** `--seed` (default 42) makes region placement, lengths,
   and classification deterministic.

### Chimeric regions

Chimeric eccDNA are assembled from 2–5 fragments. Fragments may come from
different chromosomes (**inter-chromosomal**) or from distant loci on the same
chromosome (**intra-chromosomal**); intra-chromosomal fragments are forced to be
far enough apart to be recognizable as distinct loci. The `fragments` column of
the truth BED records each fragment's coordinates, which is what enables
segment-level scoring during benchmarking.

### Optional ML export

`--generate-ml-data` (with `--ml-identity`, default 99.0) emits additional
per-candidate features useful for training/evaluating classifiers.

---

## 3. `sim-reads` — simulating sequencing reads

`sim-reads` takes eccDNA molecules and generates reads for up to three
platforms. It models eccDNA biology by **rolling-circle amplification (RCA)**:
each circle is tandem-copied before reads are drawn, so long reads can span
junctions multiple times — the hallmark signal detectors rely on.

```bash
eccbench sim-reads \
    -r hg38.fa -i sim_ecc.all.fa \
    --sample sim_ecc -o reads_out/ -t 8 \
    --meancov 30
```

Key shared options:

| Option              | Default | Meaning                                       |
| ------------------- | ------- | --------------------------------------------- |
| `--sample`          | —       | Output file prefix.                           |
| `-t/--threads`      | (req.)  | Threads for the read simulators.              |
| `--meancov`         | 30.0    | Target coverage per platform.                 |
| `--seed`            | —       | Random seed (per-molecule seeds are derived). |
| `--circular-number` | 5000    | Number of circular molecules in the pool.     |
| `--linear-number`   | 5000    | Number of linear (background) molecules.      |
| `--amp`             | 50000   | RCA amplification length (bp).                |
| `--skip-sr` / `--skip-hifi` / `--skip-ont` | off | Skip a platform. |

Reproducible per-molecule seeding: each molecule gets a deterministic seed
derived (MD5) from the base seed, the molecule ID, and the platform, so the same
inputs always yield the same reads, and the three platforms differ.

### 3a. Short reads — ART (`art_illumina`)

Illumina reads are simulated with ART. Relevant options:

| Option          | Default | Meaning                                 |
| --------------- | ------- | --------------------------------------- |
| `--sr-platform` | HS25    | ART sequencing system (e.g. HiSeq 2500).|
| `--sr-readlen`  | 150.0   | Read length (bp).                       |
| `--sr-mean`     | 400.0   | Fragment mean length.                   |
| `--sr-std`      | 125.0   | Fragment length SD.                     |

Output: `<sample>.NGS.R1.fastq` and `<sample>.NGS.R2.fastq` (paired-end).

### 3b. ONT (Nanopore) — PBSIM2 with HMM error models

ONT reads use PBSIM2's HMM error model. eccBench **bundles** the models
so you don't download them — select one with `--ont-model`:

| Model  | Basecaller / chemistry           |
| ------ | -------------------------------- |
| `R94`  | R9.4 (default)                   |
| `R95`  | R9.5                             |
| `R103` | R10.3                            |
| `P4C2` | PacBio P4-C2 (legacy CLR-style)  |
| `P5C3` | PacBio P5-C3                     |
| `P6C4` | PacBio P6-C4                     |

Read-length options:

| Option        | Default | Meaning                    |
| ------------- | ------- | -------------------------- |
| `--ont-model` | R94     | Bundled HMM model to use.  |
| `--ont-mean`  | 3000.0  | Mean read length (bp).     |
| `--ont-std`   | 2500.0  | Read-length SD (bp).       |

Internally PBSIM2 is invoked with `--hmm_model <model>.model`. If your installed
`pbsim` does not support `--hmm_model`, ONT simulation is skipped with a warning
(install `pbsim2`). Output: `<sample>.ONT.fastq`.

### 3c. HiFi (PacBio) — profile sampling

HiFi reads are generated from an empirical **sampling profile**. Two modes,
chosen by `--hifi-mode`:

- **`auto`** (default) — use the built-in profile (`HeLa_HiFi_2k`, ~2000 reads,
  mean length ~13.4 kb) unless you provide your own.
- **`sampling`** — build a profile from a FASTQ you supply with
  `--hifi-sample-fastq` (cached under `~/.eccbench/hifi_profiles/`, or
  a directory of your choice via `--hifi-profile-root`).

Length/quality shaping options:

| Option                | Default | Meaning                                  |
| --------------------- | ------- | ---------------------------------------- |
| `--hifi-profile-id`   | HeLa_HiFi_2k | Built-in/cached profile identifier. |
| `--hifi-len-min`      | 5000    | Minimum HiFi read length (bp).           |
| `--hifi-len-peak-min` | 10000   | Lower bound of the length peak.          |
| `--hifi-len-peak-max` | 25000   | Upper bound of the length peak.          |
| `--hifi-len-max`      | 60000   | Maximum HiFi read length (bp).           |
| `--hifi-qmin`         | 20      | Minimum quality.                         |
| `--hifi-qmean`        | 30      | Mean quality.                            |
| `--hifi-qsd`          | 0.0     | Quality SD.                              |

Output: `<sample>.HiFi.fastq`.

### Template files (`resource/template/*.bed`)

The package bundles template BED files (`template.simple.bed`,
`template.chimeric.bed`, and `dataset1–7` variants) describing empirical eccDNA
size/structure distributions observed in real data. They are provided as
reference distributions and are exposed through `--simple-template` /
`--chimeric-template` on `sim-reads`. The default read-simulation path samples
molecule lengths from the configured lognormal model rather than replaying a
template, so you do not need to supply template files for a standard run.

---

## 4. Ground-truth read tables

Alongside each FASTQ, `sim-reads` writes a per-read truth table so you can trace
any read back to its source eccDNA:

- `<sample>.NGS.truth.tsv`
- `<sample>.HiFi.truth.tsv`
- `<sample>.ONT.truth.tsv`

Columns:

| Column              | Meaning                                               |
| ------------------- | ----------------------------------------------------- |
| `read_id`           | The read identifier as written to the FASTQ.          |
| `platform`          | `NGS`, `HiFi`, or `ONT`.                               |
| `source_mol_id`     | The molecule the read came from.                      |
| `ecc_ids`           | The eccDNA region ID(s) that molecule represents.     |
| `repeat_count`      | RCA tandem-copy count for that molecule.              |
| `is_background`     | Whether the read came from a linear/background molecule.|
| `source_ecc_length` | Length of the source eccDNA.                          |
| `background_region` | Genomic origin for background reads.                  |

Read IDs are structured so they can be parsed back to a molecule:

- **ART:** `{mol_id}-{read_index}/{read_number}` (e.g. `ecc_1-45/2`)
- **PBSIM2:** `{mol_id}.{seq}_{read_num}` (e.g. `ecc_1.1_2`; a legacy
  `{mol_id}_{read_num}` form is also parsed)
- **HiFi simple:** `{mol_id}_hifi_{index}`

---

## 5. `simulate` — the one-command pipeline

`simulate` runs `sim-region` then `sim-reads`, laying out results under
`region/`, `rca/`, and `sequencing/` (see [Quick start](quickstart.md) for the
tree).

```bash
eccbench simulate -r hg38.fa -o sim_out/ -u 5000 -m 1000 -c 1000 --cov 30
```

Useful options:

| Option            | Default   | Meaning                                             |
| ----------------- | --------- | --------------------------------------------------- |
| `-u/-m/-c`        | 1000/0/0  | U/M/C region counts.                                |
| `--cov/--coverage`| 30.0      | Coverage; repeat the flag for several coverages.    |
| `--replicates`    | 1         | Independent replicates (seed = base seed + i).      |
| `--sample`        | sim_ecc   | Sample name / file prefix.                           |
| `--seed`          | 42        | Base random seed.                                    |
| `--skip-region`   | off       | Reuse existing eccDNA via `--input-eccdna`.         |
| `--input-eccdna`  | —         | Existing eccDNA FASTA (implies `--skip-region`).    |
| `--skip-readsim`  | off       | Regions only, no reads.                              |
| `--skip-sr/hifi/ont` | off    | Skip individual platforms.                           |
| `--config`        | —         | Load all settings from a YAML file.                 |
| `--compress`      | off       | gzip the output FASTQs.                              |
| `--dry-run`       | off       | Print the plan and exit.                             |

### Multiple coverages and replicates

```bash
# Three coverages: creates sequencing_10X/, sequencing_30X/, sequencing_50X/
eccbench simulate -r hg38.fa -o sim_out/ -u 5000 --cov 10 --cov 30 --cov 50

# Three replicates with distinct seeds → rep0/, rep1/, rep2/
eccbench simulate -r hg38.fa -o sim_out/ -u 5000 --replicates 3
```

Each replicate uses sample name `{sample}_rep{i}` and seed `{seed}+i`, so
replicates are independent but reproducible. `--replicates > 1` cannot be
combined with `--input-eccdna`.

### YAML configuration

Every knob can be set in a YAML file and loaded with `--config`. This is the
recommended way to record and share a simulation setup. The configuration object
round-trips to/from YAML, so you can generate a template, edit it, and reuse it.

---

## 6. Reproducibility checklist

- Set `--seed` (default 42) — region placement, lengths, classification, and
  per-molecule read seeds all derive from it.
- Record the exact command or a `--config` YAML alongside your results.
- Pin the external tool versions (ART, PBSIM2, minimap2) — read realism depends
  on them.
- The bundled PBSIM2 models and HiFi/ONT profiles are versioned with the
  package, so results are stable across machines for a given release.

Next: score a detector against this data in the
[benchmarking guide](benchmarking-guide.md).
