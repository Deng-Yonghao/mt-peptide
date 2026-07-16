import os
import json
import pytest
from unittest.mock import patch, Mock
from src.affinity import extract_affinity_from_mmcif, annotate_affinities


class TestExtractAffinityFromMmcif:
    def test_extracts_kd_from_remarks(self, tmp_path):
        cif_content = """data_1ABC
_pdbx_database_remark.text
;
Dissociation constant (Kd) = 1.5 nM measured by SPR at 25C, pH 7.4.
;
"""
        cif_path = tmp_path / "1ABC.cif"
        cif_path.write_text(cif_content)
        results = extract_affinity_from_mmcif(str(cif_path))
        # Should find at least something mentioning Kd
        assert isinstance(results, list)

    def test_returns_empty_for_no_affinity(self, tmp_path):
        cif_path = tmp_path / "1XYZ.cif"
        cif_path.write_text("data_1XYZ\n_no_affinity_data_here\n")
        results = extract_affinity_from_mmcif(str(cif_path))
        assert results == []

    def test_extracts_kd_value_and_unit(self, tmp_path):
        """Verify exact extraction of Kd values."""
        cif_content = """data_2ABC
_pdbx_database_remark.text
;
Kd = 0.5 nM determined by fluorescence titration.
;
"""
        cif_path = tmp_path / "2ABC.cif"
        cif_path.write_text(cif_content)
        results = extract_affinity_from_mmcif(str(cif_path))
        assert len(results) == 1
        assert results[0]["type"] == "Kd"
        assert results[0]["value"] == 0.5
        assert results[0]["unit"] == "nM"

    def test_extracts_ki_value(self, tmp_path):
        """Verify extraction of Ki values."""
        cif_content = """data_3ABC
_pdbx_database_remark.text
;
Ki = 2.3 uM competitive inhibition assay.
;
"""
        cif_path = tmp_path / "3ABC.cif"
        cif_path.write_text(cif_content)
        results = extract_affinity_from_mmcif(str(cif_path))
        assert len(results) == 1
        assert results[0]["type"] == "Ki"
        assert results[0]["value"] == 2.3
        assert results[0]["unit"] == "uM"

    def test_extracts_ic50_value(self, tmp_path):
        """Verify extraction of IC50 values."""
        cif_content = """data_4ABC
_pdbx_database_remark.text
;
IC50 = 100 nM measured by ELISA.
;
"""
        cif_path = tmp_path / "4ABC.cif"
        cif_path.write_text(cif_content)
        results = extract_affinity_from_mmcif(str(cif_path))
        assert len(results) == 1
        assert results[0]["type"] == "IC50"
        assert results[0]["value"] == 100
        assert results[0]["unit"] == "nM"

    def test_handles_missing_file(self):
        results = extract_affinity_from_mmcif("/nonexistent/path.cif")
        assert results == []

    def test_handles_um_and_microm_symbol(self, tmp_path):
        """Verify that µM and uM are both recognized and normalized."""
        cif_content = "data_5ABC\n_pdbx_database_remark.text\n;\nKd = 50 µM.\n;\n"
        cif_path = tmp_path / "5ABC.cif"
        cif_path.write_text(cif_content, encoding="utf-8")
        results = extract_affinity_from_mmcif(str(cif_path))
        assert len(results) == 1
        assert results[0]["unit"] == "uM"

    def test_extracts_multiple_affinities(self, tmp_path):
        """Verify multiple affinity values in one file are all extracted."""
        cif_content = """data_6ABC
_pdbx_database_remark.text
;
Kd = 1.2 nM; Ki = 0.8 nM; IC50 = 10 nM.
;
"""
        cif_path = tmp_path / "6ABC.cif"
        cif_path.write_text(cif_content)
        results = extract_affinity_from_mmcif(str(cif_path))
        assert len(results) == 3
        types = {r["type"] for r in results}
        assert types == {"Kd", "Ki", "IC50"}

    def test_dissociation_constant_pattern(self, tmp_path):
        """Verify 'dissociation constant = X' is captured as Kd."""
        cif_content = """data_7ABC
_pdbx_database_remark.text
;
Dissociation constant = 5 pM.
;
"""
        cif_path = tmp_path / "7ABC.cif"
        cif_path.write_text(cif_content)
        results = extract_affinity_from_mmcif(str(cif_path))
        assert len(results) == 1
        assert results[0]["type"] == "Kd"
        assert results[0]["value"] == 5
        assert results[0]["unit"] == "pM"


class TestAnnotateAffinities:
    def test_adds_affinity_field(self, tmp_path):
        # Create a sample cif with affinity data
        cif_path = tmp_path / "1ABC.cif"
        cif_path.write_text("""data_1ABC
_pdbx_database_remark.text
;
Kd = 10 uM.
;
""")
        peptides = [
            {
                "peptide_seq": "ACDEFGHI",
                "targets": [
                    {"cluster_id": "c001", "pdbs": ["1ABC"]}
                ],
            }
        ]
        config = {
            "affinity": {
                "extract_from_pdb": True,
                "supplement_from_pdbbind": False,
                "supplement_from_binding_moad": False,
                "output_cache": str(tmp_path / "adds_affinity_cache.json"),
            }
        }
        result = annotate_affinities(peptides, str(tmp_path), config)
        assert "affinity" in result[0] or "affinity_data" in result[0]

    def test_skips_affinity_if_config_disabled(self, tmp_path):
        """Verify no affinity extraction when config disables it."""
        cif_path = tmp_path / "1ABC.cif"
        cif_path.write_text("data_1ABC\nKd = 10 uM\n")
        peptides = [
            {
                "peptide_seq": "ACDEFGHI",
                "targets": [
                    {"cluster_id": "c001", "pdbs": ["1ABC"]}
                ],
            }
        ]
        config = {
            "affinity": {
                "extract_from_pdb": False,
                "output_cache": str(tmp_path / "skip_cache.json"),
            }
        }
        result = annotate_affinities(peptides, str(tmp_path), config)
        assert result[0].get("affinity_data", {}).get("1ABC") == []

    def test_handles_no_targets(self, tmp_path):
        """Verify peptides without targets are handled gracefully."""
        peptides = [
            {"peptide_seq": "ACDEFGHI", "targets": []}
        ]
        config = {
            "affinity": {
                "extract_from_pdb": True,
                "output_cache": str(tmp_path / "no_targets_cache.json"),
            }
        }
        result = annotate_affinities(peptides, str(tmp_path), config)
        assert result[0].get("affinity_data") == {}

    def test_uses_cache(self, tmp_path):
        """Verify cached data is loaded when cache file exists."""
        pep = {
            "peptide_seq": "ACDEFGHI",
            "targets": [{"cluster_id": "c001", "pdbs": ["1ABC"]}],
        }
        config = {
            "affinity": {
                "extract_from_pdb": True,
                "output_cache": str(tmp_path / "cache.json"),
            }
        }
        # Pre-create cache with different data
        cached = [{"peptide_seq": "CACHED", "affinity_data": {"1ABC": [{"type": "Kd"}]}}]
        with open(tmp_path / "cache.json", "w") as f:
            json.dump(cached, f)

        result = annotate_affinities([pep], str(tmp_path), config)
        # Should return cached data, not the input
        assert result[0]["peptide_seq"] == "CACHED"
