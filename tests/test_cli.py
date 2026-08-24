"""CLI-level tests using click's CliRunner.

These exercise argument parsing, ``--help`` for every command, and the
input-validation guards that run before any external tool is invoked. No
external binaries are required.
"""
from __future__ import annotations

import pytest
from click.testing import CliRunner

from eccbench import __version__
from eccbench.cli import main

ALL_COMMANDS = [
    "simulate",
    "sim-region",
    "sim-reads",
    "benchmark",
    "benchmark-compare",
    "circlemap",
    "cresil",
    "validate",
    "find-repeats",
    "saturation",
]


@pytest.fixture
def runner():
    return CliRunner()


class TestTopLevel:
    def test_version(self, runner):
        result = runner.invoke(main, ["--version"])
        assert result.exit_code == 0
        assert __version__ in result.output

    def test_help_lists_all_commands(self, runner):
        result = runner.invoke(main, ["--help"])
        assert result.exit_code == 0
        for cmd in ALL_COMMANDS:
            assert cmd in result.output


class TestPerCommandHelp:
    @pytest.mark.parametrize("cmd", ALL_COMMANDS)
    def test_command_help(self, runner, cmd):
        result = runner.invoke(main, [cmd, "--help"])
        assert result.exit_code == 0
        assert "Usage" in result.output


class TestBenchmarkGuards:
    def test_benchmark_requires_truth(self, runner, circleseeker_csv):
        result = runner.invoke(main, ["benchmark", "-r", str(circleseeker_csv)])
        assert result.exit_code != 0
        assert "truth" in result.output.lower()

    def test_benchmark_end_to_end(self, runner, truth_unique_bed, circleseeker_csv, tmp_path):
        out = tmp_path / "reports"
        result = runner.invoke(
            main,
            [
                "benchmark",
                "-r", str(circleseeker_csv),
                "--truth-unique", str(truth_unique_bed),
                "-o", str(out),
                "--prefix", "t",
            ],
        )
        assert result.exit_code == 0, result.output
        assert (out / "t_report.txt").exists()
        assert (out / "t_report.json").exists()
        assert (out / "t_summary.csv").exists()

    def test_benchmark_compare_requires_tool(self, runner, truth_unique_bed):
        result = runner.invoke(
            main,
            ["benchmark-compare", "--truth-unique", str(truth_unique_bed)],
        )
        assert result.exit_code != 0
        assert "tool" in result.output.lower()


class TestSimRegionGuards:
    def test_sim_region_rejects_all_zero_counts(self, runner, tmp_path):
        ref = tmp_path / "ref.fa"
        ref.write_text(">chr1\nACGT\n")
        result = runner.invoke(
            main,
            ["sim-region", "-r", str(ref), "-o", "s", "-u", "0", "-m", "0", "-c", "0"],
        )
        assert result.exit_code != 0
        assert "must be > 0" in result.output

    def test_sim_region_rejects_bad_identity(self, runner, tmp_path):
        ref = tmp_path / "ref.fa"
        ref.write_text(">chr1\nACGT\n")
        result = runner.invoke(
            main,
            ["sim-region", "-r", str(ref), "-o", "s", "-u", "10", "--identity", "150"],
        )
        assert result.exit_code != 0
        assert "identity" in result.output.lower()


class TestSimulateDryRun:
    def test_dry_run_shows_plan(self, runner, tmp_path):
        ref = tmp_path / "ref.fa"
        ref.write_text(">chr1\n" + "ACGT" * 100 + "\n")
        result = runner.invoke(
            main,
            [
                "simulate",
                "-r", str(ref),
                "-o", str(tmp_path / "out"),
                "-u", "100",
                "--dry-run",
            ],
        )
        assert result.exit_code == 0, result.output
        # The dry-run plan is printed to stdout; the region step lists the
        # requested UeccDNA count. (Log lines go to stderr, not captured here.)
        assert "dry-run" in result.output
        assert "sim-region" in result.output
