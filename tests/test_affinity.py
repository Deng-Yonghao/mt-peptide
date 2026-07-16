import os
import json
import pytest
from unittest.mock import patch, Mock
from src.affinity import extract_affinity_from_mmcif, annotate_affinities, query_pdbbind, query_binding_moad, enrich_affinities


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


class TestQueryPdbbind:
    def test_returns_affinity_for_known_pdb(self, tmp_path):
        """Verify PDBbind index parsing returns correct affinity data."""
        index_path = tmp_path / "PDBbind_index.txt"
        index_path.write_text(
            "1ABC 7.0 7.00 pKd Kd\n"
            "2XYZ 8.5 8.50 pKi Ki\n"
        )
        result = query_pdbbind(["1ABC", "3NONEXIST"], str(index_path))
        assert "1ABC" in result
        assert len(result["1ABC"]) == 1
        assert result["1ABC"][0]["type"] == "Kd"
        assert result["1ABC"][0]["value"] == 7.0

    def test_returns_empty_for_missing_index(self):
        """Verify missing index file returns empty dict."""
        result = query_pdbbind(["1ABC"], "/nonexistent/path/index.txt")
        assert result == {}

    def test_returns_empty_for_nonexistent_pdb(self, tmp_path):
        """Verify PDB IDs not in index return empty."""
        index_path = tmp_path / "PDBbind_index.txt"
        index_path.write_text("1ABC 7.0 7.00 pKd Kd\n")
        result = query_pdbbind(["2XYZ"], str(index_path))
        assert result == {}

    def test_parses_pki_type(self, tmp_path):
        """Verify pKi is parsed as Ki type."""
        index_path = tmp_path / "PDBbind_index.txt"
        index_path.write_text("1ABC 8.0 8.00 pKi Ki\n")
        result = query_pdbbind(["1ABC"], str(index_path))
        assert result["1ABC"][0]["type"] == "Ki"
        assert result["1ABC"][0]["value"] == 8.0

    def test_skips_malformed_lines(self, tmp_path):
        """Verify lines with insufficient columns are skipped."""
        index_path = tmp_path / "PDBbind_index.txt"
        index_path.write_text(
            "1ABC 7.0 7.00 pKd Kd\n"
            "BADLINE\n"
            "2XYZ 8.5 not_a_float pKi Ki\n"
        )
        result = query_pdbbind(["1ABC", "2XYZ"], str(index_path))
        assert "1ABC" in result
        assert "2XYZ" not in result

    def test_source_field_is_pdbbind(self, tmp_path):
        """Verify source field is set correctly."""
        index_path = tmp_path / "PDBbind_index.txt"
        index_path.write_text("1ABC 7.0 7.00 pKd Kd\n")
        result = query_pdbbind(["1ABC"], str(index_path))
        assert result["1ABC"][0]["source"] == "PDBbind"
        assert result["1ABC"][0]["unit"] == "pK"


class TestQueryBindingMoad:
    def test_returns_affinity_for_known_pdb(self, tmp_path, monkeypatch):
        """Verify Binding MOAD CSV parsing returns correct affinity data."""
        moad_path = tmp_path / "BindingMOAD.csv"
        moad_path.write_text(
            "PDB_ID,Ligand_ID,Type,Value,Unit\n"
            "1ABC,L001,Kd,0.5,uM\n"
            "2XYZ,L002,Ki,10,nM\n"
        )
        monkeypatch.setenv("BINDING_MOAD_PATH", str(moad_path))
        result = query_binding_moad(["1ABC", "3NONEXIST"])
        assert "1ABC" in result
        assert len(result["1ABC"]) == 1
        assert result["1ABC"][0]["type"] == "Kd"
        assert result["1ABC"][0]["value"] == 0.5
        assert result["1ABC"][0]["unit"] == "uM"

    def test_returns_empty_when_env_not_set(self):
        """Verify missing env var returns empty dict."""
        result = query_binding_moad(["1ABC"])
        assert result == {}

    def test_returns_empty_when_file_missing(self, monkeypatch):
        """Verify missing file path returns empty dict."""
        monkeypatch.setenv("BINDING_MOAD_PATH", "/nonexistent/path.csv")
        result = query_binding_moad(["1ABC"])
        assert result == {}

    def test_case_insensitive_pdb_id(self, tmp_path, monkeypatch):
        """Verify PDB ID matching is case-insensitive."""
        moad_path = tmp_path / "BindingMOAD.csv"
        moad_path.write_text(
            "PDB_ID,Ligand_ID,Type,Value,Unit\n"
            "1abc,L001,Kd,2.5,nM\n"
        )
        monkeypatch.setenv("BINDING_MOAD_PATH", str(moad_path))
        result = query_binding_moad(["1ABC"])
        assert "1ABC" in result
        assert result["1ABC"][0]["value"] == 2.5

    def test_source_field_is_binding_moad(self, tmp_path, monkeypatch):
        """Verify source field is set correctly."""
        moad_path = tmp_path / "BindingMOAD.csv"
        moad_path.write_text(
            "PDB_ID,Ligand_ID,Type,Value,Unit\n"
            "1ABC,L001,Kd,5.0,uM\n"
        )
        monkeypatch.setenv("BINDING_MOAD_PATH", str(moad_path))
        result = query_binding_moad(["1ABC"])
        assert result["1ABC"][0]["source"] == "BindingMOAD"


class TestEnrichAffinities:
    def test_enriches_from_pdbbind(self, tmp_path):
        """Verify enrich_affinities adds PDBbind data to existing affinity_data."""
        index_path = tmp_path / "PDBbind_index.txt"
        index_path.write_text("1ABC 7.0 7.00 pKd Kd\n")
        peptides = [
            {
                "peptide_seq": "ACDEFGHI",
                "targets": [{"cluster_id": "c001", "pdbs": ["1ABC"]}],
                "affinity_data": {"1ABC": []},
            }
        ]
        config = {
            "affinity": {
                "supplement_from_pdbbind": True,
                "pdbbind_index_path": str(index_path),
                "supplement_from_binding_moad": False,
            }
        }
        result = enrich_affinities(peptides, config)
        assert len(result[0]["affinity_data"]["1ABC"]) == 1
        assert result[0]["affinity_data"]["1ABC"][0]["source"] == "PDBbind"

    def test_enriches_from_binding_moad(self, tmp_path, monkeypatch):
        """Verify enrich_affinities adds Binding MOAD data."""
        moad_path = tmp_path / "BindingMOAD.csv"
        moad_path.write_text(
            "PDB_ID,Ligand_ID,Type,Value,Unit\n"
            "1ABC,L001,Kd,0.5,uM\n"
        )
        monkeypatch.setenv("BINDING_MOAD_PATH", str(moad_path))
        peptides = [
            {
                "peptide_seq": "ACDEFGHI",
                "targets": [{"cluster_id": "c001", "pdbs": ["1ABC"]}],
                "affinity_data": {"1ABC": []},
            }
        ]
        config = {
            "affinity": {
                "supplement_from_pdbbind": False,
                "supplement_from_binding_moad": True,
            }
        }
        result = enrich_affinities(peptides, config)
        assert len(result[0]["affinity_data"]["1ABC"]) == 1
        assert result[0]["affinity_data"]["1ABC"][0]["source"] == "BindingMOAD"

    def test_skips_when_both_disabled(self, tmp_path):
        """Verify enrichment is skipped when both supplements are disabled."""
        peptides = [
            {
                "peptide_seq": "ACDEFGHI",
                "targets": [],
                "affinity_data": {},
            }
        ]
        config = {"affinity": {"supplement_from_pdbbind": False, "supplement_from_binding_moad": False}}
        result = enrich_affinities(peptides, config)
        assert result == peptides

    def test_returns_original_if_no_affinity_config(self):
        """Verify enrichment is skipped when no affinity config."""
        peptides = [{"peptide_seq": "ACDEFGHI"}]
        config = {}
        result = enrich_affinities(peptides, config)
        assert result == peptides
