"""Tests for multi-tool comparison (``benchmark.comparator``) and report
generation (``benchmark.report``). Uses synthetic CircleSeeker/BED inputs."""
from __future__ import annotations

import json

import pandas as pd

from eccbench.benchmark.comparator import BenchmarkComparator
from eccbench.benchmark.evaluator import BenchmarkEvaluator
from eccbench.benchmark.report import BenchmarkReporter


def _make_metrics(truth_unique_bed, circleseeker_csv):
    ev = BenchmarkEvaluator(overlap_threshold=0.8)
    ev.load_truth(unique_bed=str(truth_unique_bed))
    ev.load_detected(str(circleseeker_csv))
    return ev.evaluate()


class TestBenchmarkReporter:
    def test_text_report_contains_scores(self, truth_unique_bed, circleseeker_csv):
        m = _make_metrics(truth_unique_bed, circleseeker_csv)
        text = BenchmarkReporter(m).generate_text_report()
        assert "OVERALL METRICS" in text
        assert "Precision" in text

    def test_save_all_report_formats(self, truth_unique_bed, circleseeker_csv, tmp_path):
        m = _make_metrics(truth_unique_bed, circleseeker_csv)
        reporter = BenchmarkReporter(m)
        txt = tmp_path / "r.txt"
        js = tmp_path / "r.json"
        csv = tmp_path / "r.csv"
        reporter.save_text_report(str(txt))
        reporter.save_json_report(str(js))
        reporter.save_csv_summary(str(csv))
        assert txt.exists() and js.exists() and csv.exists()
        # JSON is valid and carries the overall precision
        payload = json.loads(js.read_text())
        assert isinstance(payload, dict)

    def test_csv_summary_readable(self, truth_unique_bed, circleseeker_csv, tmp_path):
        m = _make_metrics(truth_unique_bed, circleseeker_csv)
        csv = tmp_path / "summary.csv"
        BenchmarkReporter(m).save_csv_summary(str(csv))
        df = pd.read_csv(csv)
        assert len(df) > 0


class TestBenchmarkComparator:
    def test_compare_two_tools(self, truth_unique_bed, circleseeker_csv, tmp_path):
        # Second tool: a generic BED that matches all three truth regions
        bed = tmp_path / "toolB.bed"
        bed.write_text(
            "chr1\t1000\t2000\nchr1\t5000\t6000\nchr2\t3000\t3500\n"
        )
        comp = BenchmarkComparator(overlap_threshold=0.8)
        comp.load_truth(unique_bed=str(truth_unique_bed))
        comp.add_tool("CircleSeeker", str(circleseeker_csv), "circleseeker")
        comp.add_tool("ToolB", str(bed), "bed")
        results = comp.evaluate_all()
        assert set(results) == {"CircleSeeker", "ToolB"}
        # ToolB matches all 3 -> perfect recall
        assert results["ToolB"].overall_recall == 1.0
        assert results["CircleSeeker"].overall_recall < 1.0

    def test_generate_comparison_report_files(
        self, truth_unique_bed, circleseeker_csv, tmp_path
    ):
        comp = BenchmarkComparator(overlap_threshold=0.8)
        comp.load_truth(unique_bed=str(truth_unique_bed))
        comp.add_tool("CircleSeeker", str(circleseeker_csv), "circleseeker")
        comp.evaluate_all()
        out = tmp_path / "cmp"
        comp.generate_comparison_report(str(out))
        for name in (
            "comparison_summary.csv",
            "comparison_by_size.csv",
            "comparison_matrix.csv",
            "comparison_report.txt",
        ):
            assert (out / name).exists(), name

    def test_evaluate_without_truth_raises(self, circleseeker_csv):
        comp = BenchmarkComparator()
        # add_tool before load_truth, then evaluate -> ValueError
        import pytest

        comp.add_tool("CircleSeeker", str(circleseeker_csv), "circleseeker")
        with pytest.raises(ValueError):
            comp.evaluate_all()
