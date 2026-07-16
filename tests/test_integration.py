"""Smoke test for full pipeline with mocked external dependencies."""

import json
import os
import pytest
from unittest.mock import patch, Mock, mock_open

# Sample config for integration testing
INTEGRATION_CONFIG = {
    "api": {
        "peptide_max_length": 29,
        "protein_min_length": 30,
        "resolution_max": 3.0,
        "methods": ["X-RAY"],
        "batch_size": 10,
        "search_cache": "data/test_search.json",
    },
    "parser": {
        "contact_distance": 5.0,
        "nmr_model": "first",
        "output_cache": "data/test_parsed.json",
    },
    "cluster": {
        "tool": "mmseqs2",
        "seq_identity": 0.30,
        "coverage": 0.80,
        "cov_mode": 1,
        "output_cache": "data/test_cluster.json",
        "tmp_dir": "data/test_mmseqs_tmp",
    },
    "analyzer": {
        "min_targets": 2,
        "min_peptide_length": 5,
        "strict_mode": True,
        "output_cache": "data/test_analyzer.json",
    },
    "affinity": {
        "extract_from_pdb": True,
        "supplement_from_pdbbind": False,
        "supplement_from_binding_moad": False,
        "output_cache": "data/test_affinity.json",
    },
    "output": {
        "dir": "output_test",
        "structures_subdir": "structures",
        "figures_subdir": "figures",
        "json_filename": "multi_target_peptides.json",
        "csv_filename": "multi_target_peptides.csv",
        "fasta_filename": "peptide_sequences.fasta",
        "network_filename": "peptide_target_network.csv",
        "manifest_filename": "structures/manifest.csv",
        "report_filename": "summary_report.md",
    },
}


class TestPipelineIntegration:
    def test_modules_import_cleanly(self):
        """Verify all modules import without errors."""
        from src import api, parser, cluster, analyzer, affinity, reporter, visualize
        assert api is not None
        assert parser is not None
        assert cluster is not None
        assert analyzer is not None
        assert affinity is not None
        assert reporter is not None
        assert visualize is not None

    def test_full_analysis_chain_with_mocked_data(self, tmp_path, monkeypatch):
        """Test analyzer -> affinity -> reporter chain with synthetic data."""
        from src.cluster import extract_protein_sequences
        from src.analyzer import find_multi_target_peptides
        from src.reporter import run_report

        # Change to tmp_path for all cache writes
        monkeypatch.chdir(tmp_path)

        # Create minimal mmCIF directory for affinity extraction
        mmcif_dir = tmp_path / "mmcif"
        mmcif_dir.mkdir()
        (mmcif_dir / "1ABC.cif").write_text("data_1ABC\n")
        (mmcif_dir / "2XYZ.cif").write_text("data_2XYZ\n")

        # Synthetic parsed results
        parsed = [
            {
                "pdb_id": "1ABC",
                "peptide_chains": [{"chain_id": "C", "seq": "ACDEFGHI", "length": 8}],
                "protein_chains": [{"entity_id": "E1", "chain_id": "A", "seq": "MKTPLSRDEF", "length": 150}],
                "interfaces": [{"pep_chain": "C", "prot_chain": "A", "contact_count": 15}],
            },
            {
                "pdb_id": "2XYZ",
                "peptide_chains": [{"chain_id": "D", "seq": "ACDEFGHI", "length": 8}],
                "protein_chains": [{"entity_id": "E2", "chain_id": "B", "seq": "QRSLVWNAKTY", "length": 200}],
                "interfaces": [{"pep_chain": "D", "prot_chain": "B", "contact_count": 22}],
            },
        ]

        cluster_map = {"1ABC_E1": "cluster_001", "2XYZ_E2": "cluster_002"}

        # Update config paths to use tmp_path
        test_config = json.loads(json.dumps(INTEGRATION_CONFIG))
        for section in ["api", "parser", "cluster", "analyzer", "affinity"]:
            test_config[section]["output_cache"] = str(tmp_path / f"test_{section}.json")
        test_config["output"]["dir"] = str(tmp_path / "output_test")

        result = find_multi_target_peptides(parsed, cluster_map, test_config)
        assert len(result) == 1
        assert result[0]["peptide_seq"] == "ACDEFGHI"
        assert result[0]["target_count"] == 2

        # Test reporter
        output_dir = test_config["output"]["dir"]
        os.makedirs(output_dir, exist_ok=True)
        report_path = run_report(result, str(mmcif_dir), output_dir, test_config)
        assert os.path.exists(report_path)
