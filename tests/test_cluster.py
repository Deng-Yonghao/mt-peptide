"""Tests for cluster module: protein sequence extraction and MMseqs2 clustering."""

import json
import os
import subprocess
import pytest
from unittest.mock import Mock, patch

from src.cluster import cluster_proteins, extract_protein_sequences, run_mmseqs2


SAMPLE_PARSED = [
    {
        "pdb_id": "1ABC",
        "protein_chains": [
            {"entity_id": "1ABC_2", "chain_id": "A", "seq": "MKTPLSRDEFGH", "length": 150},
            {"entity_id": "1ABC_3", "chain_id": "B", "seq": "MKTPLSRDEFGH", "length": 150},
        ],
    },
    {
        "pdb_id": "2XYZ",
        "protein_chains": [
            {"entity_id": "2XYZ_1", "chain_id": "C", "seq": "QRSLVWNAKTY", "length": 200},
        ],
    },
]


class TestExtractProteinSequences:
    def test_extracts_unique_sequences(self):
        """Two chains sharing the same seq should deduplicate to one entry."""
        result = extract_protein_sequences(SAMPLE_PARSED)
        # 1ABC_2 and 1ABC_3 share seq "MKTPLSRDEFGH" -> keep first occurrence only
        # 2XYZ_1 has different seq "QRSLVWNAKTY" -> unique
        assert len(result) == 2
        assert "1ABC_2" in result
        assert "2XYZ_1" in result

    def test_empty_input_returns_empty_dict(self):
        assert extract_protein_sequences([]) == {}

    def test_missing_protein_chains_key(self):
        assert extract_protein_sequences([{"pdb_id": "1ABC"}]) == {}

    def test_empty_seq_skipped(self):
        data = [
            {
                "pdb_id": "1ABC",
                "protein_chains": [
                    {"entity_id": "1", "seq": "", "length": 0},
                ],
            }
        ]
        assert extract_protein_sequences(data) == {}


class TestRunMmseqs2:
    def test_returns_cluster_map(self, tmp_path):
        """Mock subprocess.run and supply a fake cluster TSV to verify mapping.

        Use a cluster with 3+ members (same rep on multiple lines) to catch
        regressions where every TSV line gets a new cluster ID.
        """
        seq_map = {
            "ent_A": "MKTPLSRDEFGH",
            "ent_B": "MKTPLSRDEFGI",
            "ent_C": "AAAAABBBBBCC",
        }
        config = {
            "seq_identity": 0.30,
            "coverage": 0.80,
            "cov_mode": 1,
            "tmp_dir": str(tmp_path / "mmseqs_tmp"),
        }

        def fake_run(*args, **kwargs):
            out_prefix = os.path.join(config["tmp_dir"], "cluster_out")
            cluster_tsv = out_prefix + "_cluster.tsv"
            with open(cluster_tsv, "w") as f:
                # One cluster with 3 members: ent_A is rep for all three lines
                f.write("ent_A\tent_A\n")
                f.write("ent_A\tent_B\n")
                f.write("ent_A\tent_X\n")
                # Second cluster: ent_C is its own rep (singleton)
                f.write("ent_C\tent_C\n")
            return Mock(returncode=0, stdout="", stderr="")

        with patch("src.cluster.subprocess.run", side_effect=fake_run):
            result = run_mmseqs2(seq_map, config)

        assert isinstance(result, dict)
        # ent_A, ent_B, and ent_X should all share the same cluster ID
        assert result["ent_A"] == result["ent_B"]
        # ent_C should be in a different cluster
        assert result["ent_A"] != result["ent_C"]

    def test_raises_on_mmseqs2_not_found(self, tmp_path):
        config = {"tmp_dir": str(tmp_path / "mmseqs_tmp")}
        with patch("src.cluster.subprocess.run", side_effect=FileNotFoundError):
            with pytest.raises(RuntimeError, match="MMseqs2 not found"):
                run_mmseqs2({"k": "seq"}, config)

    def test_raises_on_subprocess_error(self, tmp_path):
        config = {"tmp_dir": str(tmp_path / "mmseqs_tmp")}
        side_effect = subprocess.CalledProcessError(1, "mmseqs")
        with patch("src.cluster.subprocess.run", side_effect=side_effect):
            with pytest.raises(subprocess.CalledProcessError):
                run_mmseqs2({"k": "seq"}, config)


class TestClusterProteins:
    def test_full_pipeline(self, tmp_path):
        """Verify cluster_proteins orchestrates extract -> run -> cache correctly."""
        cache_path = tmp_path / "cluster_cache.json"
        config = {
            "cluster": {
                "seq_identity": 0.30,
                "coverage": 0.80,
                "cov_mode": 1,
                "tmp_dir": str(tmp_path / "mmseqs_tmp"),
                "output_cache": str(cache_path),
            }
        }
        with patch("src.cluster.run_mmseqs2") as mock_run:
            mock_run.return_value = {"1ABC_2": "cluster_0000", "2XYZ_1": "cluster_0001"}
            result = cluster_proteins(SAMPLE_PARSED, config)
            assert len(result) == 2
            assert result["1ABC_2"] == "cluster_0000"
            assert result["2XYZ_1"] == "cluster_0001"
            mock_run.assert_called_once()

    def test_empty_results_returns_empty_dict(self, tmp_path):
        cache_path = tmp_path / "cluster_cache.json"
        config = {"cluster": {"output_cache": str(cache_path)}}
        with patch("src.cluster.run_mmseqs2") as mock_run:
            result = cluster_proteins([], config)
            assert result == {}
            mock_run.assert_not_called()

    def test_uses_cache_when_available(self, tmp_path):
        """When a cached cluster map exists, skip MMseqs2 entirely."""
        cache_path = tmp_path / "cluster_cache.json"
        cache_data = {"1ABC_2": "cluster_0000"}
        with open(cache_path, "w") as f:
            json.dump(cache_data, f)
        config = {"cluster": {"output_cache": str(cache_path)}}
        with patch("src.cluster.run_mmseqs2") as mock_run:
            result = cluster_proteins(SAMPLE_PARSED, config)
            assert result == cache_data
            mock_run.assert_not_called()
