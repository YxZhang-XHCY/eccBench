"""Tests for the tool-output format parsers in ``benchmark.parsers``.

Every parser must return the standardized schema:
    eccDNA_id, Regions, eccDNA_type, State, Length
"""
from __future__ import annotations

import pandas as pd
import pytest

from eccbench.benchmark.parsers import (
    FORMAT_PARSERS,
    SUPPORTED_FORMATS,
    parse_circlemap,
    parse_circleseeker,
    parse_cresil,
    parse_eccfinder,
    parse_generic_bed,
    parse_generic_csv,
    parse_tool_output,
)

STANDARD_COLS = {"eccDNA_id", "Regions", "eccDNA_type", "State", "Length"}


def _has_standard_schema(df: pd.DataFrame) -> bool:
    return STANDARD_COLS.issubset(set(df.columns))


class TestCircleSeekerParser:
    def test_passthrough(self, circleseeker_csv):
        df = parse_circleseeker(str(circleseeker_csv))
        assert _has_standard_schema(df)
        assert len(df) == 3

    def test_missing_columns_raises(self, tmp_path):
        bad = tmp_path / "bad.csv"
        pd.DataFrame({"foo": [1], "bar": [2]}).to_csv(bad, index=False)
        with pytest.raises(ValueError, match="missing columns"):
            parse_circleseeker(str(bad))


class TestCircleMapParser:
    def test_bed_no_header(self, tmp_path):
        bed = tmp_path / "cm.bed"
        bed.write_text("chr1\t1000\t2000\t5\t3\nchr2\t100\t400\t2\t1\n")
        df = parse_circlemap(str(bed))
        assert _has_standard_schema(df)
        assert list(df["Regions"]) == ["chr1:1000-2000", "chr2:100-400"]
        assert list(df["Length"]) == [1000, 300]
        assert set(df["eccDNA_type"]) == {"UeccDNA"}

    def test_too_few_columns_raises(self, tmp_path):
        bed = tmp_path / "bad.bed"
        bed.write_text("chr1\t1000\n")
        with pytest.raises(ValueError, match="fewer than 3 columns"):
            parse_circlemap(str(bed))


class TestCresilParser:
    def test_tab_separated(self, tmp_path):
        cr = tmp_path / "cr.tsv"
        cr.write_text(
            "id\tmerge_region\tmerge_len\tnum_region\n"
            "x\tchr2:47235815-47237959_-\t2144\t1\n"
            "y\tchr1:100-200_+;chr3:900-1000_-\t200\t2\n"
        )
        df = parse_cresil(str(cr))
        assert _has_standard_schema(df)
        # num_region == 1 -> UeccDNA, > 1 -> MeccDNA
        assert list(df["eccDNA_type"]) == ["UeccDNA", "MeccDNA"]
        # strand suffix removed, second entry has two joined regions
        assert df.iloc[0]["Regions"] == "chr2:47235815-47237959"
        assert df.iloc[1]["Regions"] == "chr1:100-200;chr3:900-1000"

    def test_missing_region_column_raises(self, tmp_path):
        cr = tmp_path / "bad.tsv"
        cr.write_text("foo\tbar\n1\t2\n")
        with pytest.raises(ValueError, match="missing region column"):
            parse_cresil(str(cr))


class TestEccFinderParser:
    def test_bed(self, tmp_path):
        bed = tmp_path / "ef.bed"
        bed.write_text("chr1\t100\t500\tecc1\t60\t+\n")
        df = parse_eccfinder(str(bed))
        assert _has_standard_schema(df)
        assert df.iloc[0]["Regions"] == "chr1:100-500"
        assert df.iloc[0]["Length"] == 400


class TestGenericBedParser:
    def test_bed_with_header_row(self, tmp_path):
        bed = tmp_path / "g.bed"
        bed.write_text("chrom\tstart\tend\nchr1\t10\t50\n")
        df = parse_generic_bed(str(bed))
        assert _has_standard_schema(df)
        assert len(df) == 1
        assert df.iloc[0]["Length"] == 40


class TestGenericCsvParser:
    def test_column_autodetect(self, tmp_path):
        csv = tmp_path / "g.csv"
        pd.DataFrame({"Chromosome": ["chr1"], "Start": [10], "End": [90]}).to_csv(
            csv, index=False
        )
        df = parse_generic_csv(str(csv))
        assert _has_standard_schema(df)
        assert df.iloc[0]["Regions"] == "chr1:10-90"
        assert df.iloc[0]["Length"] == 80

    def test_missing_columns_raises(self, tmp_path):
        csv = tmp_path / "bad.csv"
        pd.DataFrame({"a": [1], "b": [2]}).to_csv(csv, index=False)
        with pytest.raises(ValueError, match="missing required columns"):
            parse_generic_csv(str(csv))


class TestDispatch:
    def test_supported_formats_registered(self):
        assert set(SUPPORTED_FORMATS) == set(FORMAT_PARSERS)
        assert "circleseeker" in SUPPORTED_FORMATS

    def test_parse_tool_output_dispatch(self, circleseeker_csv):
        df = parse_tool_output(str(circleseeker_csv), "circleseeker")
        assert _has_standard_schema(df)

    def test_parse_tool_output_case_insensitive(self, circleseeker_csv):
        df = parse_tool_output(str(circleseeker_csv), "  CircleSeeker ")
        assert len(df) == 3

    def test_unsupported_format_raises(self, circleseeker_csv):
        with pytest.raises(ValueError, match="Unsupported format"):
            parse_tool_output(str(circleseeker_csv), "nope")
