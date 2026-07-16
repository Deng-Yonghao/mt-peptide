import pytest
from src.parser import parse_mmcif, classify_chains, process_single


class TestParseMmcif:
    def test_parses_valid_cif(self):
        result = parse_mmcif("tests/fixtures/sample.cif")
        assert result is not None
        assert result["pdb_id"] == "1SMP"
        assert result["resolution"] == 2.10
        assert result["method"] == "X-RAY DIFFRACTION"
        assert len(result["atoms"]) == 4

    def test_returns_none_on_missing_file(self):
        result = parse_mmcif("tests/fixtures/nonexistent.cif")
        assert result is None


class TestClassifyChains:
    def test_classifies_peptide_and_protein(self):
        parsed = parse_mmcif("tests/fixtures/sample.cif")
        pep_chains, prot_chains = classify_chains(
            parsed,
            {"peptide_max_length": 29, "protein_min_length": 30},
        )
        assert len(pep_chains) == 1
        assert pep_chains[0]["chain_id"] == "A"
        assert pep_chains[0]["length"] == 8
        assert len(prot_chains) == 1
        assert prot_chains[0]["chain_id"] == "B"
        assert prot_chains[0]["length"] == 120


class TestProcessSingle:
    def test_returns_complete_entry_dict(self):
        result = process_single(
            "tests/fixtures/sample.cif",
            {"parser": {"contact_distance": 5.0, "nmr_model": "first", "peptide_max_length": 29, "protein_min_length": 30}},
        )
        assert result is not None
        assert result["pdb_id"] == "1SMP"
        assert len(result["peptide_chains"]) == 1
        assert len(result["protein_chains"]) == 1
