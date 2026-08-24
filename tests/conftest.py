"""Shared pytest fixtures for the eccBench test suite.

All fixtures here build small, fully synthetic inputs on disk so that the
core benchmarking and simulation-adjacent logic can be exercised without any
external tools (ART, PBSIM2, minimap2, samtools, Circle-Map, CReSIL) or
network access.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

import pandas as pd
import pytest

# Column layout written by sim-region truth BED files and expected by the
# BenchmarkEvaluator loader:
#   chrom, start, end, name, length, strand, type, fragments
TRUTH_BED_HEADER = "chrom\tstart\tend\tname\tlength\tstrand\ttype\tfragments\n"


def _write(path: Path, text: str) -> Path:
    path.write_text(textwrap.dedent(text))
    return path


@pytest.fixture
def truth_unique_bed(tmp_path: Path) -> Path:
    """Three UeccDNA truth entries on chr1/chr2."""
    path = tmp_path / "sim.unique.bed"
    path.write_text(
        TRUTH_BED_HEADER
        + "chr1\t1000\t2000\tU1\t1000\t+\tUeccDNA\t.\n"
        + "chr1\t5000\t6000\tU2\t1000\t+\tUeccDNA\t.\n"
        + "chr2\t3000\t3500\tU3\t500\t+\tUeccDNA\t.\n"
    )
    return path


@pytest.fixture
def truth_multi_bed(tmp_path: Path) -> Path:
    """Two MeccDNA truth entries."""
    path = tmp_path / "sim.multi.bed"
    path.write_text(
        TRUTH_BED_HEADER
        + "chr3\t10000\t12000\tM1\t2000\t+\tMeccDNA\t.\n"
        + "chr4\t20000\t20800\tM2\t800\t+\tMeccDNA\t.\n"
    )
    return path


@pytest.fixture
def truth_chimeric_bed(tmp_path: Path) -> Path:
    """Two CeccDNA truth entries: one inter-chromosomal, one intra-chromosomal."""
    path = tmp_path / "sim.chimeric.bed"
    path.write_text(
        TRUTH_BED_HEADER
        # inter-chromosomal (2 fragments, different chroms)
        + "chr1\t100\t300\tC1\t500\t+\tCeccDNA\tchr1:100-300;chr2:500-800\n"
        # intra-chromosomal (2 fragments, same chrom)
        + "chr5\t100\t300\tC2\t400\t+\tCeccDNA\tchr5:100-300;chr5:900-1100\n"
    )
    return path


@pytest.fixture
def truth_dir(
    tmp_path: Path,
    truth_unique_bed: Path,
    truth_multi_bed: Path,
    truth_chimeric_bed: Path,
) -> Path:
    """A directory holding *.unique.bed / *.multi.bed / *.chimeric.bed.

    The three per-type fixtures already write into ``tmp_path`` with the
    glob-matching suffixes, so the directory is simply ``tmp_path``.
    """
    return tmp_path


@pytest.fixture
def circleseeker_csv(tmp_path: Path) -> Path:
    """A CircleSeeker-style merged_output.csv covering perfect, partial and
    false-positive detections against the unique/multi/chimeric fixtures."""
    path = tmp_path / "merged_output.csv"
    pd.DataFrame(
        [
            # exact match to U1
            {"eccDNA_id": "e1", "Regions": "chr1:1000-2000",
             "eccDNA_type": "UeccDNA", "State": "Confirmed", "Length": 1000},
            # 95% overlap of U2 -> still a match at 0.8 threshold
            {"eccDNA_id": "e2", "Regions": "chr1:5000-5950",
             "eccDNA_type": "UeccDNA", "State": "Confirmed", "Length": 950},
            # unmatched -> false positive
            {"eccDNA_id": "e3", "Regions": "chr9:100-200",
             "eccDNA_type": "UeccDNA", "State": "Inferred", "Length": 100},
        ]
    ).to_csv(path, index=False)
    return path
