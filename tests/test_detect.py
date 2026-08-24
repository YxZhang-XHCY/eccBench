"""Tests for the detector-wrapper entry points in ``eccbench.detect``.

The wrappers shell out to external binaries (Circle-Map, CReSIL, bwa,
samtools, fastp, minimap2). Without those tools, the wrappers must fail
early and clearly on missing inputs / missing tools rather than crashing
deep inside. These tests only exercise that fail-fast behavior with tiny
synthetic inputs; a full pipeline run requires the external tools and is
marked ``network``.
"""
from __future__ import annotations

import pytest

from eccbench.detect.circlemap import (
    _has_bwa_index,
    _resolve_circlemap_executable,
    run_circlemap_pipeline,
)


class TestCircleMapHelpers:
    def test_resolve_executable_returns_none_when_absent(self, monkeypatch):
        import eccbench.detect.circlemap as cm

        monkeypatch.setattr(cm.shutil, "which", lambda name: None)
        assert _resolve_circlemap_executable() is None

    def test_resolve_executable_finds_candidate(self, monkeypatch):
        import eccbench.detect.circlemap as cm

        monkeypatch.setattr(
            cm.shutil, "which", lambda name: "/usr/bin/x" if name == "Circle-Map" else None
        )
        assert _resolve_circlemap_executable() == "Circle-Map"

    def test_has_bwa_index_false_when_missing(self, tmp_path):
        ref = tmp_path / "ref.fa"
        ref.write_text(">chr1\nACGT\n")
        assert _has_bwa_index(ref) is False

    def test_has_bwa_index_true_when_all_present(self, tmp_path):
        ref = tmp_path / "ref.fa"
        ref.write_text(">chr1\nACGT\n")
        for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            (tmp_path / ("ref.fa" + ext)).write_text("")
        assert _has_bwa_index(ref) is True


class TestCircleMapFailFast:
    def test_missing_fastq_raises_file_not_found(self, tmp_path):
        ref = tmp_path / "ref.fa"
        ref.write_text(">chr1\nACGT\n")
        with pytest.raises(FileNotFoundError):
            run_circlemap_pipeline(
                fastq1=str(tmp_path / "missing_R1.fq"),
                fastq2=str(tmp_path / "missing_R2.fq"),
                reference=str(ref),
                output_dir=str(tmp_path / "out"),
                sample_name="s",
            )

    def test_missing_tool_raises_runtime_error(self, tmp_path, monkeypatch):
        import eccbench.detect.circlemap as cm

        # All inputs exist, but Circle-Map is not resolvable -> RuntimeError
        for name in ("R1.fq", "R2.fq"):
            (tmp_path / name).write_text("@r\nACGT\n+\nIIII\n")
        ref = tmp_path / "ref.fa"
        ref.write_text(">chr1\nACGT\n")
        monkeypatch.setattr(cm.shutil, "which", lambda name: None)
        with pytest.raises(RuntimeError, match="Circle-Map"):
            run_circlemap_pipeline(
                fastq1=str(tmp_path / "R1.fq"),
                fastq2=str(tmp_path / "R2.fq"),
                reference=str(ref),
                output_dir=str(tmp_path / "out"),
                sample_name="s",
            )


@pytest.mark.network
class TestExternalPipelines:
    """Placeholder for full pipeline runs requiring external binaries.

    Deselected by default via ``-m "not network"``. Enabled only in an
    environment where Circle-Map, CReSIL, bwa, samtools, fastp and minimap2
    are installed on PATH.
    """

    def test_requires_external_tools(self):
        pytest.skip("Full detector pipelines require external binaries on PATH")
