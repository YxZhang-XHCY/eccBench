# Contributing to eccBench

Thanks for your interest in improving eccBench. This document explains
how to set up a development environment, run the checks, and submit changes.

## Development setup

```bash
git clone https://github.com/leoxqy/CircleSeeker.git
cd eccBench

# Create an isolated environment (conda recommended for the external tools)
conda create -n eccbench-dev python=3.11
conda activate eccbench-dev

# Install the package with development dependencies
pip install -e ".[dev]"
```

The `dev` extra installs `ruff`, `pytest`, `pytest-cov`, `black`, `isort`, and
`mypy`.

### External tools (optional for most development)

The Python code in this package is fully testable without external binaries.
Running the actual simulation/detection pipelines, however, requires tools that
are **not** pip-installable and must be on your `PATH`:

```bash
conda install -c bioconda minimap2 samtools bwa fastp art pbsim2 circle-map cresil
```

## Running the checks

Before opening a pull request, make sure both the linter and the test suite
pass — this is exactly what CI runs.

```bash
# Lint (must be clean)
ruff check .

# Unit tests (external-tool tests are deselected via the 'network' marker)
pytest -m "not network"

# With coverage
pytest -m "not network" --cov=eccbench --cov-report=term-missing
```

To run the full suite including tests that need external binaries (only works
if those tools are installed):

```bash
pytest
```

## Coding conventions

- **Style / linting** is enforced by `ruff` (configuration in `pyproject.toml`,
  line length 88, rule sets `E W F I B C4 UP`). Run `ruff check --fix .` to
  auto-apply safe fixes.
- **Type hints** are encouraged. Modules use
  `from __future__ import annotations` so that modern annotation syntax
  (`X | None`, `list[str]`) works on the minimum supported Python (3.9).
- **Public functions** should have docstrings describing arguments, return
  values, and any side effects (files written, tools invoked).

## Adding tests

- Put new tests under `tests/` as `test_*.py`.
- Tests must use small, synthetic inputs and must not require network access or
  external binaries by default.
- Any test that genuinely needs an external tool must be decorated with
  `@pytest.mark.network` so it is skipped in the default run and in CI.
- Reusable fixtures (synthetic truth BEDs, detection CSVs) live in
  `tests/conftest.py`.

## Supported Python versions

The package targets **Python 3.9–3.12**. CI runs the test matrix across all
four; please keep new code compatible with 3.9.

## Submitting changes

1. Fork the repository and create a topic branch.
2. Make your change, add or update tests, and update `CHANGELOG.md` under an
   *Unreleased* heading.
3. Ensure `ruff check .` and `pytest -m "not network"` pass.
4. Open a pull request describing the motivation and the change.

## License

By contributing, you agree that your contributions are licensed under the
project's GNU GPL-3.0-or-later license.
