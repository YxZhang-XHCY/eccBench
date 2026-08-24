"""Unit tests for the metric data structures in ``benchmark.metrics``.

These are pure arithmetic checks with no I/O and no external tools.
"""
from __future__ import annotations

import pytest

from eccbench.benchmark.metrics import (
    BenchmarkMetrics,
    ConfusionMatrix,
    LengthBinMetrics,
    StateMetrics,
    TypeMetrics,
)


class TestTypeMetrics:
    def test_precision_recall_f1(self):
        m = TypeMetrics(
            ecc_type="UeccDNA",
            truth_count=10,
            detected_count=8,
            true_positive=6,
        )
        assert m.precision == pytest.approx(6 / 8)
        assert m.recall == pytest.approx(6 / 10)
        assert m.f1_score == pytest.approx(2 * 0.75 * 0.6 / (0.75 + 0.6))

    def test_zero_detected_precision_is_zero(self):
        m = TypeMetrics(ecc_type="UeccDNA", truth_count=5, detected_count=0)
        assert m.precision == 0.0
        assert m.false_positive_rate == 0.0

    def test_zero_truth_recall_is_zero(self):
        m = TypeMetrics(ecc_type="UeccDNA", truth_count=0, detected_count=3)
        assert m.recall == 0.0

    def test_f1_zero_when_p_and_r_zero(self):
        m = TypeMetrics(ecc_type="UeccDNA", truth_count=0, detected_count=0)
        assert m.f1_score == 0.0

    def test_false_positive_rate(self):
        m = TypeMetrics(
            ecc_type="UeccDNA",
            detected_count=10,
            true_positive=7,
            false_positive=3,
        )
        assert m.false_positive_rate == pytest.approx(0.3)

    def test_perfect_scores(self):
        m = TypeMetrics(
            ecc_type="UeccDNA",
            truth_count=4,
            detected_count=4,
            true_positive=4,
        )
        assert m.precision == 1.0
        assert m.recall == 1.0
        assert m.f1_score == 1.0


class TestChimericTypeMetrics:
    def test_segment_accuracy(self):
        m = TypeMetrics(
            ecc_type="CeccDNA",
            total_matched_segments=8,
            total_truth_segments=10,
        )
        assert m.segment_accuracy == pytest.approx(0.8)

    def test_segment_accuracy_zero_truth(self):
        m = TypeMetrics(ecc_type="CeccDNA")
        assert m.segment_accuracy == 0.0

    def test_inter_intra_precision_recall(self):
        m = TypeMetrics(
            ecc_type="CeccDNA",
            inter_chr_truth=4,
            inter_chr_tp=3,
            inter_chr_detected=5,
            intra_chr_truth=2,
            intra_chr_tp=2,
            intra_chr_detected=2,
        )
        assert m.inter_chr_precision == pytest.approx(3 / 5)
        assert m.inter_chr_recall == pytest.approx(3 / 4)
        assert m.intra_chr_precision == 1.0
        assert m.intra_chr_recall == 1.0


class TestStateMetrics:
    def test_precision_and_fpr(self):
        s = StateMetrics(
            state="Confirmed",
            total_count=10,
            matched_count=8,
            unmatched_count=2,
        )
        assert s.precision == pytest.approx(0.8)
        assert s.false_positive_rate == pytest.approx(0.2)

    def test_empty_state(self):
        s = StateMetrics(state="Inferred")
        assert s.precision == 0.0
        assert s.false_positive_rate == 0.0


class TestLengthBinMetrics:
    def test_recall(self):
        b = LengthBinMetrics(
            bin_label="1kb-5kb",
            bin_min=1000,
            bin_max=5000,
            truth_count=20,
            true_positive=15,
        )
        assert b.recall == pytest.approx(0.75)

    def test_recall_zero_truth(self):
        b = LengthBinMetrics(bin_label="x", bin_min=0, bin_max=1)
        assert b.recall == 0.0


class TestConfusionMatrix:
    def test_default_types_initialised(self):
        cm = ConfusionMatrix()
        for t in ("UeccDNA", "MeccDNA", "CeccDNA"):
            assert t in cm.matrix
            assert cm.matrix[t]["UeccDNA"] == 0

    def test_add_accumulates(self):
        cm = ConfusionMatrix()
        cm.add("UeccDNA", "MeccDNA", 2)
        cm.add("UeccDNA", "MeccDNA")
        assert cm.matrix["UeccDNA"]["MeccDNA"] == 3

    def test_to_dataframe_shape(self):
        cm = ConfusionMatrix()
        cm.add("UeccDNA", "UeccDNA", 5)
        df = cm.to_dataframe()
        assert list(df.index) == ["UeccDNA", "MeccDNA", "CeccDNA"]
        assert df.loc["UeccDNA", "UeccDNA"] == 5


class TestBenchmarkMetrics:
    def test_overall_precision_recall_f1(self):
        m = BenchmarkMetrics(
            total_truth=100,
            total_detected=80,
            total_true_positive=60,
        )
        assert m.overall_precision == pytest.approx(0.75)
        assert m.overall_recall == pytest.approx(0.6)
        assert m.overall_f1 == pytest.approx(2 * 0.75 * 0.6 / (0.75 + 0.6))

    def test_overall_zero_guards(self):
        m = BenchmarkMetrics()
        assert m.overall_precision == 0.0
        assert m.overall_recall == 0.0
        assert m.overall_f1 == 0.0

    def test_init_types_states_bins(self):
        m = BenchmarkMetrics()
        m.init_types()
        m.init_states()
        m.init_length_bins()
        assert set(m.by_type) == {"UeccDNA", "MeccDNA", "CeccDNA"}
        assert set(m.by_state) == {"Confirmed", "Inferred"}
        assert "1kb-5kb" in m.by_length

    def test_summary_dict_keys(self):
        m = BenchmarkMetrics(total_truth=1, total_detected=1, total_true_positive=1)
        d = m.summary_dict()
        for key in ("precision", "recall", "f1_score", "true_positive"):
            assert key in d
        assert d["precision"] == 1.0
