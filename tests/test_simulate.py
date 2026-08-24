"""Tests for the pure-Python parts of the simulation subsystem.

These cover:
- bundled resource files (PBSIM2 HMM models, HiFi/ONT profiles, template BEDs)
- read-ID parsers for ART / PBSIM2 output
- deterministic per-molecule seeding
- the UnifiedSimulateConfig round-trip and validation

The actual read generation (seqsim/libsim/fqsim, sim-region) shells out to
ART/PBSIM2/minimap2/samtools and is covered by the network-marked tests in
test_external_tools.py, which are skipped when those binaries are absent.
"""
from __future__ import annotations

from importlib.resources import files

import pytest

import eccbench.simulate.resource as resource_pkg
from eccbench.simulate.readsim import (
    BUILTIN_HIFI_PROFILE_ID,
    _clean_read_id,
    _generate_molecule_seed,
    _parse_int_or_str,
    parse_art_read_id,
    parse_hifi_simple_read_id,
    parse_pbsim_read_id,
)
from eccbench.simulate.unified_config import UnifiedSimulateConfig

EXPECTED_MODELS = {"R94", "R95", "R103", "P4C2", "P5C3", "P6C4"}


class TestBundledResources:
    def test_all_pbsim2_models_present(self):
        pbsim2 = files(resource_pkg) / "pbsim2"
        found = {p.name[:-6] for p in pbsim2.iterdir() if p.name.endswith(".model")}
        assert EXPECTED_MODELS.issubset(found)

    @pytest.mark.parametrize("model", sorted(EXPECTED_MODELS))
    def test_model_file_nonempty(self, model):
        path = files(resource_pkg) / "pbsim2" / f"{model}.model"
        assert path.is_file()
        assert len(path.read_bytes()) > 0

    def test_builtin_hifi_profile_stats_present(self):
        stats = (
            files(resource_pkg)
            / "profiles"
            / f"sample_profile_{BUILTIN_HIFI_PROFILE_ID}.stats"
        )
        assert stats.is_file()

    def test_ont_profile_stats_present(self):
        stats = files(resource_pkg) / "profiles" / "ont_profile_R9_PromethION_2k.stats"
        assert stats.is_file()

    def test_template_beds_present(self):
        template = files(resource_pkg) / "template"
        names = {p.name for p in template.iterdir() if p.name.endswith(".bed")}
        assert "template.simple.bed" in names
        assert "template.chimeric.bed" in names

    def test_template_bed_is_tab_delimited(self):
        # BED template: chrom, start, end, length, name
        path = files(resource_pkg) / "template" / "template.simple.bed"
        first = path.read_text().splitlines()[0].split("\t")
        assert len(first) >= 5
        # start/end/length parse as integers
        assert first[1].isdigit() and first[2].isdigit()


class TestReadIdHelpers:
    def test_clean_read_id_strips_at_and_comment(self):
        assert _clean_read_id("@mol_1-3/1 extra info") == "mol_1-3/1"

    def test_parse_int_or_str(self):
        assert _parse_int_or_str("42") == 42
        assert _parse_int_or_str("abc") == "abc"


class TestArtReadIdParser:
    def test_standard_format(self):
        r = parse_art_read_id("mol_123-45/1")
        assert r["mol_id"] == "mol_123"
        assert r["read_index"] == 45
        assert r["read_number"] == 1

    def test_read_two(self):
        assert parse_art_read_id("mol_123-45/2")["read_number"] == 2

    def test_with_at_prefix_and_comment(self):
        r = parse_art_read_id("@mol_9-1/2 length=150")
        assert r["mol_id"] == "mol_9"
        assert r["read_number"] == 2


class TestPbsimReadIdParser:
    def test_new_format(self):
        r = parse_pbsim_read_id("ecc_1.1_2")
        assert r["mol_id"] == "ecc_1"
        assert r["read_index"] == 2

    def test_legacy_format(self):
        r = parse_pbsim_read_id("ecc_1_2")
        assert r["mol_id"] == "ecc_1"
        assert r["read_index"] == 2

    def test_no_separator(self):
        assert parse_pbsim_read_id("ecc")["mol_id"] == "ecc"


class TestHifiSimpleReadIdParser:
    def test_hifi_format(self):
        r = parse_hifi_simple_read_id("mol_9_hifi_15")
        assert r["mol_id"] == "mol_9"
        assert r["read_index"] == 15


class TestMoleculeSeed:
    def test_deterministic(self):
        a = _generate_molecule_seed(42, "mol_1", "ONT")
        b = _generate_molecule_seed(42, "mol_1", "ONT")
        assert a == b

    def test_within_int31_range(self):
        seed = _generate_molecule_seed(7, "mol_x")
        assert 0 <= seed < 2**31

    def test_platform_changes_seed(self):
        assert _generate_molecule_seed(42, "mol_1", "ONT") != _generate_molecule_seed(
            42, "mol_1", "NGS"
        )

    def test_mol_id_changes_seed(self):
        assert _generate_molecule_seed(42, "mol_1") != _generate_molecule_seed(
            42, "mol_2"
        )


class TestUnifiedSimulateConfig:
    def test_defaults_validate_clean(self):
        cfg = UnifiedSimulateConfig()
        assert cfg.validate() == []

    def test_dict_round_trip(self):
        cfg = UnifiedSimulateConfig()
        cfg.region.num_unique = 123
        cfg.threads = 4
        restored = UnifiedSimulateConfig.from_dict(cfg.to_dict())
        assert restored.region.num_unique == 123
        assert restored.threads == 4

    def test_yaml_round_trip(self, tmp_path):
        cfg = UnifiedSimulateConfig()
        cfg.region.num_multi = 50
        yml = tmp_path / "cfg.yaml"
        cfg.to_yaml(str(yml))
        assert yml.exists()
        restored = UnifiedSimulateConfig.from_yaml(str(yml))
        assert restored.region.num_multi == 50

    def test_validate_flags_all_zero_counts(self):
        cfg = UnifiedSimulateConfig()
        cfg.region.num_unique = 0
        cfg.region.num_multi = 0
        cfg.region.num_chimeric = 0
        warnings = cfg.validate()
        assert len(warnings) >= 1

    def test_validate_flags_bad_threads(self):
        cfg = UnifiedSimulateConfig()
        cfg.threads = 0
        assert any("threads" in w for w in cfg.validate())


class TestGenomeLengthContigFiltering:
    """Regression: microbial RefSeq accessions (with underscores, e.g.
    NC_001422.1) must NOT be dropped by the human alt/random-contig filter,
    or the simulator cannot handle plasmid/phage/microbial references.
    See lite_utils.utilities.genome_length()."""

    def _write_fa(self, tmp_path, records):
        import pysam
        fa = tmp_path / "ref.fa"
        with open(fa, "w") as fh:
            for name, seq in records:
                fh.write(f">{name}\n{seq}\n")
        pysam.faidx(str(fa))
        return str(fa)

    def test_microbial_accession_survives_filter(self, tmp_path):
        from eccbench.simulate.lite_utils import utilities
        fa = self._write_fa(tmp_path, [
            ("NC_001422.1", "ACGT" * 50),   # phiX174-style accession (underscore)
            ("J01749.1", "TTGG" * 50),       # pBR322-style accession
            ("chr1_KI270706v1_random", "AAAA" * 50),  # human alt contig -> should drop
        ])
        util = utilities(reference=fa)
        idx = list(util.genome_length().index)
        assert "NC_001422.1" in idx
        assert "J01749.1" in idx
        assert "chr1_KI270706v1_random" not in idx

    def test_resolve_chrom_finds_accession(self, tmp_path):
        from eccbench.simulate.lite_utils import utilities
        fa = self._write_fa(tmp_path, [("NC_001422.1", "ACGT" * 50)])
        util = utilities(reference=fa)
        assert util.resolve_chrom("NC_001422.1") == "NC_001422.1"
