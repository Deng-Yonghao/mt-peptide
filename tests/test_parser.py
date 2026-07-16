import pytest
from src.parser import parse_mmcif, classify_chains, process_single, detect_interfaces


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


class TestDetectInterfaces:
    def test_finds_contacts_within_threshold(self):
        parsed = parse_mmcif("tests/fixtures/sample.cif")
        pep_chains, prot_chains = classify_chains(
            parsed, {"peptide_max_length": 29, "protein_min_length": 30}
        )
        interfaces = detect_interfaces(parsed, pep_chains, prot_chains, 5.0)
        # Atom A/CA at (1,2,3) and B/CA at (1.5,2.5,3.5) -> distance ~0.87 < 5.0
        # Atom A/CA at (4,5,6) and B/CA at (1.5,2.5,3.5) -> distance ~4.33 < 5.0
        # Atom A/CA at (1,2,3) and B/CA at (20,20,20) -> distance ~31.2 > 5.0
        # Atom A/CA at (4,5,6) and B/CA at (20,20,20) -> distance ~26.0 > 5.0
        assert len(interfaces) >= 1
        iface = interfaces[0]
        assert iface["pep_chain"] == "A"
        assert iface["prot_chain"] == "B"
        assert iface["unique_atom_contacts"] >= 1

    def test_returns_empty_for_no_contacts(self):
        parsed = {
            "atoms": [
                {"asym_id": "A", "entity_id": "1", "x": 0.0, "y": 0.0, "z": 0.0},
                {"asym_id": "B", "entity_id": "2", "x": 100.0, "y": 100.0, "z": 100.0},
            ]
        }
        pep = [{"chain_id": "A", "entity_id": "1"}]
        prot = [{"chain_id": "B", "entity_id": "2"}]
        interfaces = detect_interfaces(parsed, pep, prot, 5.0)
        assert len(interfaces) == 1
        assert interfaces[0]["unique_atom_contacts"] == 0
