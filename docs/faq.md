# FAQ

### Do I need the external tools to score my detector?

No. `benchmark` and `benchmark-compare` are pure Python. You only need the
external tools (ART, PBSIM2, minimap2, samtools, bwa, fastp, Circle-Map, CReSIL)
to **simulate reads** or to run the **detector wrappers**. If you already have a
detector's output and a truth BED, you can score it with nothing else installed.

### What is "overlap" exactly — is it reciprocal?

It is `intersection / min(detected_length, truth_length)` — the denominator is
the **shorter** of the two intervals, so it is *not* a symmetric reciprocal
overlap. A shorter interval fully contained in a longer one scores 1.0. See the
worked table in the [benchmarking guide](benchmarking-guide.md#the-matching-rule).
The default threshold is 0.8; change it with `--overlap`.

### Which truth files does `--truth-dir` look for?

It globs the directory for files ending in `.unique.bed`, `.multi.bed`, and
`.chimeric.bed`. After `simulate`, point it at the `region/` subdirectory
(`--truth-dir sim_out/region/`).

### My detector output isn't CircleSeeker CSV. How do I score it?

`benchmark -r` assumes CircleSeeker `merged_output.csv`. For any other format,
use `benchmark-compare`, which takes an explicit format tag:

```bash
eccbench benchmark-compare --tool MyTool result.bed bed --truth-dir sim_out/region/ -o out/
```

Supported tags: `circleseeker`, `circlemap`, `cresil`, `eccfinder`, `bed`,
`csv`.

### How do I make simulations reproducible?

Set `--seed` (default 42). Region placement, length sampling, classification,
and per-molecule read seeds are all derived from it. Record the full command or
a `--config` YAML, and pin your external tool versions. The bundled PBSIM2
models and HiFi/ONT profiles are versioned with the package.

### ONT simulation is being skipped — why?

Your installed `pbsim` does not support the `--hmm_model` interface. Install
`pbsim2` from bioconda. eccBench checks for this at runtime and warns
rather than failing the whole run.

### Can I simulate several coverages or replicates at once?

Yes. Repeat `--cov` for several coverages (each gets a `sequencing_<N>X/`
directory), and use `--replicates N` for independent replicates (each in
`rep<i>/` with seed `base+i`). The two can be combined; `--replicates > 1`
cannot be combined with `--input-eccdna`.

### What are the three eccDNA types?

- **UeccDNA (U)** — unique single-locus circles.
- **MeccDNA (M)** — circles mapping to multiple near-identical loci.
- **CeccDNA (C)** — chimeric circles built from 2–5 fragments.

Metrics are reported per type, so you can see where a detector struggles.

### Where are the PBSIM2 models and profiles stored?

They are packaged inside the installed package under
`eccbench/simulate/resource/` (`pbsim2/*.model`, `profiles/*.stats`,
`template/*.bed`) and located automatically — you don't manage them.

### How do I run the test suite?

```bash
pip install -e ".[dev]"
pytest -m "not network"
```

Tests needing external binaries are marked `network` and skipped by default.

### What Python versions are supported?

Python 3.9–3.12. CI runs the full matrix across all four.

### Where do I report bugs?

On the project repository:
<https://github.com/leoxqy/CircleSeeker>.
