"""Unit and integration tests for ``benchmark.evaluator.BenchmarkEvaluator``.

Covers the static geometry helpers (overlap ratio, region/segment parsing),
single-region matching, chimeric segment matching, and the full evaluate()
path against synthetic ground truth. No external tools are used.
"""
from __future__ import annotations

import pandas as pd
import pytest

from eccbench.benchmark.evaluator import BenchmarkEvaluator


class TestOverlapRatio:
    """_overlap_ratio uses overlap / min(len1, len2)."""

    def test_identical_intervals(self):
        assert BenchmarkEvaluator._overlap_ratio(100, 200, 100, 200) == 1.0

    def test_no_overlap(self):
        assert BenchmarkEvaluator._overlap_ratio(0, 100, 200, 300) == 0.0

    def test_touching_intervals(self):
        # [0,100) and [100,200) share no length
        assert BenchmarkEvaluator._overlap_ratio(0, 100, 100, 200) == 0.0

    def test_contained_interval_ratio_is_one(self):
        # Smaller interval fully inside the larger -> overlap == min length
        assert BenchmarkEvaluator._overlap_ratio(0, 1000, 0, 100) == 1.0

    def test_half_overlap(self):
        assert BenchmarkEvaluator._overlap_ratio(0, 1000, 500, 1500) == pytest.approx(0.5)

    def test_zero_length_interval(self):
        assert BenchmarkEvaluator._overlap_ratio(100, 100, 100, 200) == 0.0

    def test_partial_overlap_uses_min_length_denominator(self):
        # overlap is 200bp; min length is 1000bp -> 0.2 (NOT reciprocal:
        # the ratio is overlap / min(len1, len2), so a shifted equal-length
        # interval that overlaps by 200 scores 0.2, not 0.9).
        assert BenchmarkEvaluator._overlap_ratio(1000, 2000, 1800, 2800) == pytest.approx(
            0.2
        )

    def test_ninety_percent_threshold_boundary(self):
        # A shorter interval overlapping the larger by exactly 90% of the
        # SHORTER length: overlap 900 / min(1000, 1000) ... here both are
        # 1000 wide but offset by 100 -> overlap 900 / 1000 = 0.9.
        assert BenchmarkEvaluator._overlap_ratio(0, 1000, 100, 1100) == pytest.approx(0.9)


class TestParseRegions:
    def test_single_region(self):
        assert BenchmarkEvaluator._parse_regions("chr1:100-200") == [("chr1", 100, 200)]

    def test_strand_suffix_ignored(self):
        assert BenchmarkEvaluator._parse_regions("chr1:100-200(+)") == [("chr1", 100, 200)]

    def test_semicolon_separator(self):
        assert BenchmarkEvaluator._parse_regions("chr1:100-200;chr2:300-400") == [
            ("chr1", 100, 200),
            ("chr2", 300, 400),
        ]

    def test_pipe_separator(self):
        assert BenchmarkEvaluator._parse_regions("chr1:100-200|chr2:300-400") == [
            ("chr1", 100, 200),
            ("chr2", 300, 400),
        ]

    def test_garbage_returns_empty(self):
        assert BenchmarkEvaluator._parse_regions("not-a-region") == []


class TestParseTruthSegments:
    def test_multi_segment(self):
        segs = BenchmarkEvaluator._parse_truth_segments("chr1:100-200;chr2:300-400")
        assert segs == [("chr1", 100, 200), ("chr2", 300, 400)]

    def test_placeholder_returns_empty(self):
        assert BenchmarkEvaluator._parse_truth_segments(".") == []
        assert BenchmarkEvaluator._parse_truth_segments("nan") == []
        assert BenchmarkEvaluator._parse_truth_segments("") == []


class TestClassifyChimericSegments:
    def test_inter_chromosomal(self):
        segs = [("chr1", 0, 100), ("chr2", 0, 100)]
        assert BenchmarkEvaluator._classify_chimeric_segments(segs) == "inter-chromosomal"

    def test_intra_chromosomal(self):
        segs = [("chr1", 0, 100), ("chr1", 500, 600)]
        assert BenchmarkEvaluator._classify_chimeric_segments(segs) == "intra-chromosomal"

    def test_single_segment_unknown(self):
        assert BenchmarkEvaluator._classify_chimeric_segments([("chr1", 0, 100)]) == "unknown"


class TestChimericPairMatching:
    def test_full_match_same_order(self):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        truth = [("chr1", 100, 300), ("chr2", 500, 800)]
        det = [("chr1", 100, 300), ("chr2", 500, 800)]
        is_match, matched = ev._match_chimeric_pair(truth, det)
        assert is_match is True
        assert matched == 2

    def test_full_match_permuted_order(self):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        truth = [("chr1", 100, 300), ("chr2", 500, 800)]
        det = [("chr2", 500, 800), ("chr1", 100, 300)]
        is_match, matched = ev._match_chimeric_pair(truth, det)
        assert is_match is True
        assert matched == 2

    def test_partial_match(self):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        truth = [("chr1", 100, 300), ("chr2", 500, 800)]
        # second segment does not overlap truth's second segment
        det = [("chr1", 100, 300), ("chr2", 5000, 5300)]
        is_match, matched = ev._match_chimeric_pair(truth, det)
        assert is_match is False
        assert matched == 1

    def test_segment_count_difference_too_large(self):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        truth = [("chr1", 0, 100)]
        det = [("chr1", 0, 100), ("chr2", 0, 100), ("chr3", 0, 100)]
        is_match, matched = ev._match_chimeric_pair(truth, det)
        assert is_match is False
        assert matched == 0

    def test_empty_inputs(self):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        assert ev._match_chimeric_pair([], [("chr1", 0, 100)]) == (False, 0)


class TestLengthBinning:
    def test_bins_assigned(self):
        ev = BenchmarkEvaluator()
        assert ev._get_length_bin(300) == "<500bp"
        assert ev._get_length_bin(700) == "500bp-1kb"
        assert ev._get_length_bin(3000) == "1kb-5kb"
        assert ev._get_length_bin(20000) == "5kb-50kb"
        assert ev._get_length_bin(100000) == ">50kb"


class TestLoadTruth:
    def test_load_from_dir_globs_files(self, truth_dir):
        ev = BenchmarkEvaluator()
        ev.load_truth(truth_dir=str(truth_dir))
        assert ev.truth_u is not None and len(ev.truth_u) == 3
        assert ev.truth_m is not None and len(ev.truth_m) == 2
        assert ev.truth_c is not None and len(ev.truth_c) == 2

    def test_load_individual_file(self, truth_unique_bed):
        ev = BenchmarkEvaluator()
        ev.load_truth(unique_bed=str(truth_unique_bed))
        assert len(ev.truth_u) == 3
        # header row was stripped and dtypes coerced
        assert ev.truth_u["length"].dtype.kind in ("i", "u")


class TestEvaluateEndToEnd:
    def test_unique_only(self, truth_unique_bed, circleseeker_csv):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        ev.load_truth(unique_bed=str(truth_unique_bed))
        ev.load_detected(str(circleseeker_csv))
        m = ev.evaluate()
        # e1 and e2 match U1/U2; e3 is FP; U3 is missed (FN)
        assert m.total_truth == 3
        assert m.total_detected == 3
        assert m.total_true_positive == 2
        assert m.total_false_positive == 1
        assert m.total_false_negative == 1
        assert m.overall_precision == pytest.approx(2 / 3)
        assert m.overall_recall == pytest.approx(2 / 3)

    def test_overlap_threshold_rejects_low_overlap(self, truth_unique_bed, tmp_path):
        # Detection chr1:1800-2300 vs U1 chr1:1000-2000:
        # overlap = 200bp, min length = 500bp -> 0.4 < 0.8 -> not a match.
        det = tmp_path / "det.csv"
        pd.DataFrame(
            [{"eccDNA_id": "e1", "Regions": "chr1:1800-2300",
              "eccDNA_type": "UeccDNA", "State": "Confirmed", "Length": 500}]
        ).to_csv(det, index=False)
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        ev.load_truth(unique_bed=str(truth_unique_bed))
        ev.load_detected(str(det))
        m = ev.evaluate()
        assert m.total_true_positive == 0
        assert m.total_false_positive == 1

    def test_perfect_detection(self, truth_unique_bed, tmp_path):
        det = tmp_path / "perfect.csv"
        pd.DataFrame(
            [
                {"eccDNA_id": "e1", "Regions": "chr1:1000-2000",
                 "eccDNA_type": "UeccDNA", "State": "Confirmed", "Length": 1000},
                {"eccDNA_id": "e2", "Regions": "chr1:5000-6000",
                 "eccDNA_type": "UeccDNA", "State": "Confirmed", "Length": 1000},
                {"eccDNA_id": "e3", "Regions": "chr2:3000-3500",
                 "eccDNA_type": "UeccDNA", "State": "Confirmed", "Length": 500},
            ]
        ).to_csv(det, index=False)
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        ev.load_truth(unique_bed=str(truth_unique_bed))
        ev.load_detected(str(det))
        m = ev.evaluate()
        assert m.overall_precision == 1.0
        assert m.overall_recall == 1.0
        assert m.overall_f1 == 1.0

    def test_chimeric_full_match(self, truth_chimeric_bed, tmp_path):
        det = tmp_path / "cecc.csv"
        pd.DataFrame(
            [{"eccDNA_id": "c1", "Regions": "chr1:100-300;chr2:500-800",
              "eccDNA_type": "CeccDNA", "State": "Confirmed", "Length": 500}]
        ).to_csv(det, index=False)
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        ev.load_truth(chimeric_bed=str(truth_chimeric_bed))
        ev.load_detected(str(det))
        m = ev.evaluate()
        cecc = m.by_type["CeccDNA"]
        assert m.total_true_positive == 1
        assert cecc.total_matched_segments == 2
        assert cecc.inter_chr_tp == 1

    def test_evaluate_without_detection_raises(self, truth_unique_bed):
        ev = BenchmarkEvaluator()
        ev.load_truth(unique_bed=str(truth_unique_bed))
        with pytest.raises(ValueError):
            ev.evaluate()

    def test_false_positive_details(self, truth_unique_bed, circleseeker_csv):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        ev.load_truth(unique_bed=str(truth_unique_bed))
        ev.load_detected(str(circleseeker_csv))
        ev.evaluate()
        fp = ev.get_false_positive_details()
        assert list(fp["eccDNA_id"]) == ["e3"]

    def test_unmatched_truth_details(self, truth_unique_bed, circleseeker_csv):
        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        ev.load_truth(unique_bed=str(truth_unique_bed))
        ev.load_detected(str(circleseeker_csv))
        ev.evaluate()
        missed = ev.get_unmatched_truth_details()
        assert set(missed["name"]) == {"U3"}


class TestNativeNgsSchemaNormalization:
    """CircleSeeker >= 2.0.0 native NGS output (``*_ngs_circles.csv``) uses
    lowercase ``eccdna_type`` + ``chr/start/end/length`` with no ``State`` or
    ``Regions`` column. ``load_detected`` must normalize it to the unified
    evaluator schema so the same scorer handles NGS and HiFi outputs.
    """

    def test_ngs_columns_are_normalized(self, tmp_path):
        native = pd.DataFrame({
            "eccDNA_id": ["NGS_Uecc00001", "NGS_Mecc00001", "NGS_Cecc00001"],
            "chr": ["Chr1", "Chr2", "Chr3"],
            "start": [1000, 2000, 3000],
            "end": [1500, 2600, 3700],
            "length": [500, 600, 700],
            "eccdna_type": ["Uecc", "Mecc", "Cecc"],
        })
        p = tmp_path / "sample_ngs_circles.csv"
        native.to_csv(p, index=False)

        ev = BenchmarkEvaluator(overlap_threshold=0.9)
        ev.load_detected(str(p))
        d = ev.detected

        # Type names mapped Uecc/Mecc/Cecc -> UeccDNA/MeccDNA/CeccDNA.
        assert list(d["eccDNA_type"]) == ["UeccDNA", "MeccDNA", "CeccDNA"]
        # Regions synthesized as chr:start-end.
        assert d["Regions"].iloc[0] == "Chr1:1000-1500"
        # Length + a permissive default State are present.
        assert d["Length"].iloc[1] == 600
        assert set(d["State"]) == {"Confirmed"}

    def test_unified_schema_passes_through_unchanged(self, tmp_path):
        unified = pd.DataFrame({
            "eccDNA_id": ["e1"],
            "eccDNA_type": ["UeccDNA"],
            "State": ["Confirmed"],
            "Length": [500],
            "Regions": ["Chr1:1000-1500"],
        })
        p = tmp_path / "merged_output.csv"
        unified.to_csv(p, index=False)
        ev = BenchmarkEvaluator(overlap_threshold=0.9)
        ev.load_detected(str(p))
        assert ev.detected["eccDNA_type"].iloc[0] == "UeccDNA"
        assert ev.detected["Regions"].iloc[0] == "Chr1:1000-1500"

    def test_hifi_summary_schema_is_normalized(self, tmp_path):
        """CircleSeeker HiFi output (``*_eccDNA_summary.csv``) keys on ``type``
        + ``state`` (Confirmed/Inferred) with ``chr/start/end/length``. The
        normalizer must map these to the unified schema so HiFi results score
        with the same evaluator as NGS."""
        hifi = pd.DataFrame({
            "eccDNA_id": ["UeccDNA0001", "UeccDNA0002"],
            "type": ["Uecc", "Uecc"],
            "state": ["Confirmed", "Inferred"],
            "chr": ["NC_001422.1", "J01749.1"],
            "start": [0, 0],
            "end": [5386, 4361],
            "length": [5386, 4361],
        })
        p = tmp_path / "mh_30_eccDNA_summary.csv"
        hifi.to_csv(p, index=False)

        ev = BenchmarkEvaluator(overlap_threshold=0.8)
        ev.load_detected(str(p))
        d = ev.detected

        assert list(d["eccDNA_type"]) == ["UeccDNA", "UeccDNA"]
        assert d["Regions"].iloc[0] == "NC_001422.1:0-5386"
        # Native Confirmed/Inferred state is preserved, not overwritten.
        assert list(d["State"]) == ["Confirmed", "Inferred"]
        assert d["Length"].iloc[1] == 4361


class TestOneToOneMatching:
    """Greedy one-to-one truth<->detection matching: a single truth element
    must not be counted as a true positive more than once. If two detection
    rows both overlap the same truth (e.g. a full-length circle plus a
    sub-fragment of it), the second is a false positive, never a second TP.
    This keeps TP + FN == total_truth and recall <= 100%.
    """

    def test_duplicate_detection_of_one_truth_is_not_double_counted(self, tmp_path):
        truth = tmp_path / "truth.unique.bed"
        # One truth element: phiX174-like, 0-5386.
        truth.write_text("phiX174\t0\t5386\tU_truth\t5386\t+\tU\t.\n")

        detected = pd.DataFrame({
            "eccDNA_id": ["d_full", "d_subfrag"],
            "eccDNA_type": ["UeccDNA", "UeccDNA"],
            "State": ["Confirmed", "Inferred"],
            "Length": [5386, 810],
            # Both overlap the same single truth element.
            "Regions": ["phiX174:0-5386", "phiX174:0-810"],
        })
        det_csv = tmp_path / "merged_output.csv"
        detected.to_csv(det_csv, index=False)

        ev = BenchmarkEvaluator(overlap_threshold=0.1)
        ev.load_truth(unique_bed=str(truth))
        ev.load_detected(str(det_csv))
        m = ev.evaluate()

        # Exactly one TP for the one truth element; recall cannot exceed 100%.
        assert m.total_truth == 1
        assert m.total_true_positive == 1
        assert m.total_false_negative == 0
        # TP + FN == total_truth invariant holds.
        assert m.total_true_positive + m.total_false_negative == m.total_truth
        # The redundant second detection is a false positive.
        assert m.total_false_positive == 1
