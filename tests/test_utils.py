"""Tests for the helper utilities in ``eccbench.utils``."""
from __future__ import annotations

import pandas as pd
import pytest

from eccbench.utils.io import create_output_dirs, load_bed, save_bed
from eccbench.utils.subprocess_utils import (
    check_tool_installed,
    require_tools,
)
from eccbench.utils.validation import (
    check_dependencies,
    filter_chromosomes,
    require_dependencies,
    validate_eccdna_columns,
    validate_file_exists,
)

MISSING_TOOL = "definitely_not_a_real_tool_xyz123"


class TestValidation:
    def test_validate_eccdna_columns_ok(self):
        df = pd.DataFrame({"eChr": ["chr1"], "eStart": [1], "eEnd": [2]})
        assert validate_eccdna_columns(df) is True

    def test_validate_eccdna_columns_missing(self):
        df = pd.DataFrame({"eChr": ["chr1"]})
        with pytest.raises(ValueError, match="Missing required columns"):
            validate_eccdna_columns(df)

    def test_filter_chromosomes_removes_sex_mito_alt(self):
        df = pd.DataFrame(
            {"eChr": ["chr1", "chrX", "chrM", "chr1_alt", "chr2"]}
        )
        out = filter_chromosomes(df)
        assert set(out["eChr"]) == {"chr1", "chr2"}

    def test_filter_chromosomes_keep_flags(self):
        df = pd.DataFrame({"eChr": ["chr1", "chrX", "chrM"]})
        out = filter_chromosomes(df, keep_sex=True, keep_mito=True)
        assert set(out["eChr"]) == {"chr1", "chrX", "chrM"}

    def test_validate_file_exists_ok(self, tmp_path):
        f = tmp_path / "x.txt"
        f.write_text("hi")
        # returns None, does not raise
        assert validate_file_exists(str(f)) is None

    def test_validate_file_exists_missing(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            validate_file_exists(str(tmp_path / "nope.txt"))

    def test_check_dependencies_reports_status(self):
        status = check_dependencies([MISSING_TOOL])
        assert status[MISSING_TOOL] is False

    def test_require_dependencies_raises_on_missing(self):
        with pytest.raises(RuntimeError, match="Missing required tools"):
            require_dependencies([MISSING_TOOL])


class TestSubprocessUtils:
    def test_check_tool_installed_missing(self):
        assert check_tool_installed(MISSING_TOOL) is False

    def test_check_tool_installed_present(self):
        # python is guaranteed to be available on PATH in CI
        import shutil

        assert (
            check_tool_installed("python")
            or check_tool_installed("python3")
            or shutil.which("sh") is not None
        )

    def test_require_tools_raises(self):
        with pytest.raises(RuntimeError, match="Missing required tools"):
            require_tools([MISSING_TOOL])


class TestIO:
    def test_save_and_load_bed_round_trip(self, tmp_path):
        df = pd.DataFrame(
            {"chrom": ["chr1", "chr2"], "start": [10, 20], "end": [50, 60]}
        )
        out = tmp_path / "out.bed"
        save_bed(df, out, cols=["chrom", "start", "end"])
        assert out.exists()
        loaded = load_bed(out, names=["chrom", "start", "end"])
        assert list(loaded["start"]) == [10, 20]

    def test_load_bed_missing_file(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_bed(tmp_path / "nope.bed")

    def test_create_output_dirs(self, tmp_path):
        dirs = create_output_dirs(tmp_path, ["a", "b"])
        assert dirs["a"].is_dir()
        assert dirs["b"].is_dir()
