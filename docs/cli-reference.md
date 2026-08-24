# CLI reference

The command-line entry point is `eccbench`. Every command supports `--help`.

```
eccbench [OPTIONS] COMMAND [ARGS]...
```

| Command             | Group        | Purpose                                          |
| ------------------- | ------------ | ------------------------------------------------ |
| [`simulate`](#simulate)           | Simulation   | Region + read simulation pipeline.  |
| [`sim-region`](#sim-region)       | Simulation   | Simulate eccDNA regions.            |
| [`sim-reads`](#sim-reads)         | Simulation   | Simulate reads from eccDNA.         |
| [`benchmark`](#benchmark)         | Benchmarking | Score one detector.                 |
| [`benchmark-compare`](#benchmark-compare) | Benchmarking | Compare detectors.          |
| [`circlemap`](#circlemap)         | Detection    | Circle-Map pipeline.                |
| [`cresil`](#cresil)               | Detection    | CReSIL pipeline.                    |
| [`validate`](#validate)           | Auxiliary    | Validate candidates (amplicon).     |
| [`find-repeats`](#find-repeats)   | Auxiliary    | Terminal repeats (BLAST).           |
| [`saturation`](#saturation)       | Auxiliary    | Saturation curve.                   |

```bash
eccbench --version
eccbench --help
```

This reference lists the options exactly as reported by each command's `--help`.
For narrative usage see the [simulation guide](simulation-guide.md) and
[benchmarking guide](benchmarking-guide.md).

---

## simulate

One-command pipeline: `sim-region` + `sim-reads`, with multi-coverage and
multi-replicate support.

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-r, --reference PATH` | (required) | Reference genome FASTA (must exist). |
| `-o, --output PATH` | (required) | Output directory. |
| `-u, --num-unique INT` | 1000 | Number of UeccDNA to simulate. |
| `-m, --num-multi INT` | 0 | Number of MeccDNA. |
| `-c, --num-chimeric INT` | 0 | Number of CeccDNA. |
| `--cov, --coverage FLOAT` | 30.0 | Coverage; repeat the flag for several coverages. |
| `-t, --threads INT` | 8 | Threads. |
| `--seed INT` | 42 | Base random seed. |
| `--replicates INT` | 1 | Independent replicates (seed = base + i). |
| `--sample TEXT` | sim_ecc | Sample name / file prefix. |
| `--skip-readsim` | off | Regions only, no reads. |
| `--skip-region` | off | Skip region generation (use `--input-eccdna`). |
| `--input-eccdna PATH` | — | Existing eccDNA FASTA (implies `--skip-region`). |
| `--skip-sr` / `--skip-hifi` / `--skip-ont` | off | Skip a platform. |
| `--config PATH` | — | Load configuration from YAML. |
| `--compress` | off | gzip output FASTQs. |
| `--dry-run` | off | Print the execution plan and exit. |
| `-v, --verbose` | off | Verbose logging. |

```bash
eccbench simulate -r hg38.fa -o sim_out/ -u 5000 -m 1000 -c 1000 --cov 30
```

---

## sim-region

Simulate eccDNA regions (Unique / Multi / Chimeric) from a reference genome and
classify them with minimap2.

**Core options**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-r, --reference PATH` | (required) | Reference genome FASTA. |
| `-o, --output-prefix TEXT` | (required) | Output filename prefix. |
| `-d, --output-dir PATH` | — | Output directory. |
| `-u, --num-unique INT` | 1000 | Number of UeccDNA. |
| `-m, --num-multi INT` | 0 | Number of MeccDNA. |
| `-c, --num-chimeric INT` | 0 | Number of CeccDNA. |
| `-t, --threads INT` | 8 | Threads. |
| `--seed INT` | 42 | Random seed. |

**Length distribution**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--mode FLOAT` | 400.0 | Lognormal mode (peak length, bp). |
| `--sigma FLOAT` | 0.8 | Lognormal shape parameter. |
| `--tail-weight FLOAT` | 0.05 | Probability of drawing from the long tail. |
| `--tail-min INT` | 5000 | Tail lower bound (bp). |
| `--tail-max INT` | 500000 | Tail upper bound (bp). |
| `--min-length INT` | 100 | Minimum length. |
| `--max-length INT` | 500000 | Maximum length. |
| `--max-length-multi INT` | 10000 | Maximum length for MeccDNA. |

**Classification thresholds**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--identity FLOAT` | 99.0 | Minimum alignment identity (%). |
| `--min-coverage FLOAT` | 90.0 | Minimum query coverage (%). |
| `--length-consistency FLOAT` | 99.0 | Alignment vs. region length (%). |
| `--multi-coverage FLOAT` | 95.0 | Coverage (%) per M locus. |
| `--max-secondary INT` | 50 | Max secondary alignments. |
| `--no-hit-policy [skip\|unique]` | skip | Handling of unmapped candidates. |

**minimap2 / candidates / output**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--split-by-length` | off | Split long candidates for alignment. |
| `--split-length INT` | 10000 | Split length (bp). |
| `--minimap-preset-short TEXT` | map-hifi | Preset for short candidates. |
| `--minimap-preset-long TEXT` | map-hifi | Preset for long candidates. |
| `--multiplier-u FLOAT` | 2.0 | Candidate multiplier for U. |
| `--multiplier-m FLOAT` | 10.0 | Candidate multiplier for M. |
| `--keep-tmp` | off | Keep temporary files. |
| `--generate-ml-data` | off | Emit ML feature data. |
| `--ml-identity FLOAT` | 99.0 | Identity threshold for ML labels. |
| `-v, --verbose` | off | Verbose logging. |

```bash
eccbench sim-region -r hg38.fa -o sim_ecc -d region_out/ -u 1000 -m 200 -c 200
```

---

## sim-reads

Simulate NGS / HiFi / ONT reads from eccDNA molecules (via ART and PBSIM2).

**Core / pool / amplification**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--sample TEXT` | — | Output file prefix. |
| `-o, --output PATH` | (required) | Output directory. |
| `-t, --threads INT` | (required) | Threads. |
| `--meancov FLOAT` | 30.0 | Target coverage per platform. |
| `--seed INT` | — | Random seed (per-molecule seeds derived from it). |
| `-r, --ref PATH` | — | Reference FASTA (required unless `--pool-csv`). |
| `-i, --eccdna-fasta PATH` | — | eccDNA sequences to simulate from. |
| `--pool-csv PATH` | — | Pre-built molecule pool CSV. |
| `--circular-number INT` | 5000 | Circular molecules in the pool. |
| `--linear-number INT` | 5000 | Linear (background) molecules. |
| `--amp INT` | 50000 | RCA amplification length (bp). |
| `--skip-sr` / `--skip-hifi` / `--skip-ont` | off | Skip a platform. |
| `--simple-ratio FLOAT` | — | Ratio of simple molecules. |
| `--simple-template PATH` | — | Template for simple molecules. |
| `--chimeric-template PATH` | — | Template for chimeric molecules. |

**Short-read (ART)**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--sr-platform TEXT` | HS25 | ART sequencing system. |
| `--sr-mean FLOAT` | 400.0 | Fragment mean length. |
| `--sr-std FLOAT` | 125.0 | Fragment length SD. |
| `--sr-readlen FLOAT` | 150.0 | Read length (bp). |

**ONT (PBSIM2)**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--ont-model TEXT` | R94 | Bundled HMM model (R94/R95/R103/P4C2/P5C3/P6C4). |
| `--ont-mean FLOAT` | 3000.0 | Mean read length (bp). |
| `--ont-std FLOAT` | 2500.0 | Read-length SD (bp). |

**HiFi (profile sampling)**

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--hifi-sample-fastq PATH` | — | FASTQ to build a HiFi profile from. |
| `--hifi-mode [auto\|sampling]` | auto | Use built-in profile or sample one. |
| `--hifi-profile-id TEXT` | HeLa_HiFi_2k | Built-in/cached profile ID. |
| `--hifi-profile-root PATH` | — | Directory to cache HiFi profiles. |
| `--hifi-len-min INT` | 5000 | Minimum read length. |
| `--hifi-len-peak-min INT` | 10000 | Length peak lower bound. |
| `--hifi-len-peak-max INT` | 25000 | Length peak upper bound. |
| `--hifi-len-max INT` | 60000 | Maximum read length. |
| `--hifi-qmin INT` | 20 | Minimum quality. |
| `--hifi-qmean INT` | 30 | Mean quality. |
| `--hifi-qsd FLOAT` | 0.0 | Quality SD. |
| `-v, --verbose` | off | Verbose logging. |

```bash
eccbench sim-reads -r hg38.fa -i sim_ecc.all.fa --sample sim_ecc -o reads/ -t 8 --meancov 30
```

---

## benchmark

Score one detector against ground truth (precision / recall / F1).

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-r, --result PATH` | (required) | Detection result (CircleSeeker `merged_output.csv`). |
| `--truth-dir PATH` | — | Directory of truth BEDs (`*.unique/*.multi/*.chimeric.bed`). |
| `--truth-unique PATH` | — | UeccDNA ground-truth BED. |
| `--truth-multi PATH` | — | MeccDNA ground-truth BED. |
| `--truth-chimeric PATH` | — | CeccDNA ground-truth BED. |
| `-o, --output PATH` | cwd | Output directory for reports. |
| `--prefix TEXT` | benchmark | Output filename prefix. |
| `--overlap FLOAT` | 0.8 | Minimum overlap ratio for a match. |
| `--format [text\|json\|csv\|all]` | all | Report format(s). |
| `-v, --verbose` | off | Verbose output. |

At least one of `--truth-dir` or a `--truth-*` file is required.

```bash
eccbench benchmark -r merged_output.csv --truth-dir sim_out/region/ -o reports/ --prefix cs
```

---

## benchmark-compare

Compare several detectors against the same ground truth.

| Option | Default | Description |
| ------ | ------- | ----------- |
| `--tool NAME FILE FORMAT` | (≥1 required) | A tool to compare (repeatable). Format one of: circleseeker, circlemap, cresil, eccfinder, bed, csv. |
| `--truth-dir PATH` | — | Directory of truth BEDs. |
| `--truth-unique/multi/chimeric PATH` | — | Individual truth BEDs. |
| `-o, --output PATH` | benchmark_comparison | Output directory. |
| `--overlap FLOAT` | 0.8 | Minimum overlap ratio. |
| `-v, --verbose` | off | Verbose output. |

```bash
eccbench benchmark-compare \
    --tool CircleSeeker cs.csv circleseeker \
    --tool Circle-Map cm.bed circlemap \
    --truth-dir sim_out/region/ -o comparison/
```

---

## circlemap

Run the Circle-Map detection pipeline (fastp QC → BWA → Circle-Map).

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-1, --fastq1 TEXT` | (required) | Read 1 FASTQ. |
| `-2, --fastq2 TEXT` | (required) | Read 2 FASTQ. |
| `-r, --reference TEXT` | (required) | Reference FASTA (uncompressed). |
| `-o, --output TEXT` | (required) | Output directory. |
| `-s, --sample TEXT` | (required) | Sample name. |
| `-t, --threads INT` | 8 | Threads. |
| `--skip-fastp` | off | Use input FASTQ as-is (no QC). |
| `--min-mapq INT` | 0 | Min MAPQ for the discordant BAM. |
| `--auto-index` | off | Auto-generate BWA/samtools indices if missing. |
| `--keep-intermediate / --cleanup-intermediate` | keep | Keep intermediate BAMs. |
| `-v, --verbose` | off | Debug logging. |

```bash
eccbench circlemap -1 R1.fq -2 R2.fq -r hg38.fa -o cm_out/ -s sample --auto-index
```

---

## cresil

Run the CReSIL pipeline for long reads (trim → identify → optional annotate).

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-i, --input TEXT` | (required) | Input FASTQ (long reads). |
| `--mmi TEXT` | (required) | minimap2 index (`.mmi`). |
| `-r, --reference TEXT` | (required) | Reference FASTA. |
| `-o, --output TEXT` | (required) | Output directory. |
| `--rmsk TEXT` | — | RepeatMasker BED (for annotation). |
| `--cpg TEXT` | — | CpG islands BED (for annotation). |
| `--gene TEXT` | — | Gene annotation BED (for annotation). |
| `-t, --threads INT` | 8 | Threads. |

Annotation runs only if all of `--rmsk`, `--cpg`, `--gene` are given.

```bash
eccbench cresil -i reads.fastq --mmi hg38.mmi -r hg38.fa -o cresil_out/
```

---

## validate

Validate eccDNA candidates from amplicon sequencing (junction-centered
reference + alignment).

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-i, --input TEXT` | (required) | eccDNA candidates TSV. |
| `-1, --fastq1 TEXT` | (required) | Amplicon reads R1. |
| `-2, --fastq2 TEXT` | (required) | Amplicon reads R2. |
| `-r, --reference TEXT` | (required) | Reference FASTA. |
| `-o, --output TEXT` | (required) | Output directory. |
| `-t, --threads INT` | 8 | Threads. |

---

## find-repeats

Find terminal repeats at eccDNA breakpoints using BLAST.

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-i, --input TEXT` | (required) | eccDNA candidates TSV. |
| `-g, --genome TEXT` | (required) | Reference genome FASTA. |
| `-o, --output TEXT` | (required) | Output CSV file. |
| `-t, --threads INT` | 8 | Threads. |
| `--tolerance INT` | 5 | Breakpoint tolerance (bp). |

---

## saturation

Generate a saturation curve by subsampling assembled reads and re-running
detection.

| Option | Default | Description |
| ------ | ------- | ----------- |
| `-i, --input TEXT` | (required) | Assembled reads FASTA. |
| `-r, --reference TEXT` | (required) | Reference genome FASTA. |
| `-o, --output TEXT` | (required) | Output directory. |
| `-p, --prefix TEXT` | (required) | Sample prefix. |
| `-t, --threads INT` | 8 | Threads. |

---

!!! note "Defaults"
    Defaults above are taken from each command's `--help`. Where `--help` does
    not print a default for `--threads`, the effective default is 8.
