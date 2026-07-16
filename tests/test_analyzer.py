"""Tests for analyzer module: multi-target peptide identification."""

import pytest
from src.analyzer import (
    build_peptide_target_map,
    strict_mode_filter,
    find_multi_target_peptides,
)

SAMPLE_PARSED = [
    {
        "pdb_id": "1ABC",
        "peptide_chains": [{"chain_id": "C", "seq": "ACDEFGHI", "length": 8}],
        "protein_chains": [{"chain_id": "A", "entity_id": "2", "seq": "MKT...", "length": 150}],
        "interfaces": [
            {"pep_chain": "C", "prot_chain": "A", "contact_count": 15}
        ],
    },
    {
        "pdb_id": "2XYZ",
        "peptide_chains": [{"chain_id": "D", "seq": "ACDEFGHI", "length": 8}],
        "protein_chains": [{"chain_id": "B", "entity_id": "1", "seq": "QRS...", "length": 200}],
        "interfaces": [
            {"pep_chain": "D", "prot_chain": "B", "contact_count": 22}
        ],
    },
    {
        "pdb_id": "3DEF",
        "peptide_chains": [{"chain_id": "E", "seq": "ZZZZZZZZ", "length": 8}],
        "protein_chains": [{"chain_id": "F", "entity_id": "1", "seq": "LNV...", "length": 180}],
        "interfaces": [
            {"pep_chain": "E", "prot_chain": "F", "contact_count": 10}
        ],
    },
]

SAMPLE_CLUSTER = {
    "1ABC_2": "cluster_001",
    "2XYZ_1": "cluster_002",
    "3DEF_1": "cluster_001",  # same cluster as 1ABC_2 but different PDB
}


class TestBuildPeptideTargetMap:
    def test_maps_peptides_to_clusters(self):
        result = build_peptide_target_map(SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert "ACDEFGHI" in result
        assert result["ACDEFGHI"] == {"cluster_001", "cluster_002"}
        assert "ZZZZZZZZ" in result
        assert result["ZZZZZZZZ"] == {"cluster_001"}

    def test_empty_parsed_returns_empty_dict(self):
        assert build_peptide_target_map([], SAMPLE_CLUSTER) == {}

    def test_missing_interfaces_returns_empty_for_peptide(self):
        data = [{"pdb_id": "1ABC", "peptide_chains": [{"chain_id": "C", "seq": "PEPTIDE"}], "interfaces": []}]
        result = build_peptide_target_map(data, SAMPLE_CLUSTER)
        assert result == {}

    def test_skips_zero_contact_interfaces(self):
        data = [
            {
                "pdb_id": "1ABC",
                "peptide_chains": [{"chain_id": "C", "seq": "PEPTIDE"}],
                "protein_chains": [{"chain_id": "A", "seq": "PROT"}],
                "interfaces": [{"pep_chain": "C", "prot_chain": "A", "contact_count": 0}],
            }
        ]
        result = build_peptide_target_map(data, SAMPLE_CLUSTER)
        assert result == {}

    def test_skips_empty_peptide_seq(self):
        data = [
            {
                "pdb_id": "1ABC",
                "peptide_chains": [{"chain_id": "C", "seq": ""}],
                "interfaces": [{"pep_chain": "C", "prot_chain": "A", "contact_count": 5}],
            }
        ]
        result = build_peptide_target_map(data, SAMPLE_CLUSTER)
        assert result == {}


class TestStrictModeFilter:
    def test_keeps_clusters_from_different_pdbs(self):
        pep_map = {"ACDEFGHI": {"cluster_001", "cluster_002"}}
        result = strict_mode_filter(pep_map, SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert "ACDEFGHI" in result
        assert result["ACDEFGHI"] == {"cluster_001", "cluster_002"}

    def test_removes_single_pdb_peptide(self):
        """A peptide whose target cluster evidence is from only 1 PDB is removed."""
        pep_map = {"ACDEFGHI": {"cluster_001"}}
        result = strict_mode_filter(pep_map, SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert result == {}

    def test_keeps_single_cluster_from_multiple_pdbs(self):
        """A peptide with one cluster but evidence from 2+ PDBs is kept."""
        parsed = [
            {
                "pdb_id": "1ABC",
                "peptide_chains": [{"chain_id": "C", "seq": "ACDEFGHI", "length": 8}],
                "protein_chains": [{"chain_id": "A", "entity_id": "5", "seq": "MKT...", "length": 150}],
                "interfaces": [
                    {"pep_chain": "C", "prot_chain": "A", "contact_count": 15}
                ],
            },
            {
                "pdb_id": "2XYZ",
                "peptide_chains": [{"chain_id": "D", "seq": "ACDEFGHI", "length": 8}],
                "protein_chains": [{"chain_id": "B", "entity_id": "5", "seq": "QRS...", "length": 200}],
                "interfaces": [
                    {"pep_chain": "D", "prot_chain": "B", "contact_count": 22}
                ],
            },
        ]
        cluster = {"1ABC_5": "cluster_001", "2XYZ_5": "cluster_001"}
        pep_map = {"ACDEFGHI": {"cluster_001"}}
        result = strict_mode_filter(pep_map, parsed, cluster)
        assert "ACDEFGHI" in result
        assert result["ACDEFGHI"] == {"cluster_001"}

    def test_removes_cluster_with_no_evidence(self):
        pep_map = {"NOPEPTIDE": {"cluster_999"}}
        result = strict_mode_filter(pep_map, SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert result == {}

    def test_handles_empty_map(self):
        result = strict_mode_filter({}, SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert result == {}


class TestFindMultiTargetPeptides:
    def test_finds_peptide_with_two_targets(self, tmp_path):
        config = {
            "analyzer": {
                "min_targets": 2,
                "min_peptide_length": 5,
                "strict_mode": True,
                "output_cache": str(tmp_path / "mt_peptides.json"),
            }
        }
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        # ACDEFGHI has cluster_001 and cluster_002 (from different PDBs) -> multi-target
        # ZZZZZZZZ has only cluster_001 -> single-target
        assert len(result) == 1
        assert result[0]["peptide_seq"] == "ACDEFGHI"
        assert result[0]["target_count"] == 2

    def test_respects_min_targets(self, tmp_path):
        config = {
            "analyzer": {
                "min_targets": 3,
                "min_peptide_length": 5,
                "strict_mode": True,
                "output_cache": str(tmp_path / "mt_peptides2.json"),
            }
        }
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        assert len(result) == 0

    def test_respects_min_peptide_length(self, tmp_path):
        config = {
            "analyzer": {
                "min_targets": 2,
                "min_peptide_length": 10,
                "strict_mode": True,
                "output_cache": str(tmp_path / "mt_peptides3.json"),
            }
        }
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        # ACDEFGHI is length 8, which is < 10
        assert len(result) == 0

    def test_uses_cache_when_available(self, tmp_path):
        cache_path = tmp_path / "cached_mt.json"
        import json
        cached = [
            {
                "peptide_seq": "CACHEDPEP",
                "peptide_length": 9,
                "target_count": 2,
                "targets": [],
                "promiscuity_rank": 1,
            }
        ]
        with open(cache_path, "w") as f:
            json.dump(cached, f)
        config = {
            "analyzer": {
                "output_cache": str(cache_path),
            }
        }
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        assert len(result) == 1
        assert result[0]["peptide_seq"] == "CACHEDPEP"

    def test_strict_mode_false_keeps_single_target_peptides(self, tmp_path):
        config = {
            "analyzer": {
                "min_targets": 1,
                "min_peptide_length": 5,
                "strict_mode": False,
                "output_cache": str(tmp_path / "mt_peptides4.json"),
            }
        }
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        # Without strict mode, all peptides with >=1 target are returned
        assert len(result) == 2
        seqs = {r["peptide_seq"] for r in result}
        assert seqs == {"ACDEFGHI", "ZZZZZZZZ"}

    def test_result_has_correct_structure(self, tmp_path):
        config = {
            "analyzer": {
                "min_targets": 2,
                "min_peptide_length": 5,
                "strict_mode": True,
                "output_cache": str(tmp_path / "mt_peptides5.json"),
            }
        }
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        entry = result[0]
        assert "peptide_seq" in entry
        assert "peptide_length" in entry
        assert "target_count" in entry
        assert "targets" in entry
        assert "promiscuity_rank" in entry
        assert entry["peptide_length"] == 8
        assert entry["promiscuity_rank"] == 1
        # Check targets structure
        for target in entry["targets"]:
            assert "cluster_id" in target
            assert "pdbs" in target
            assert "representative_seq" in target

    def test_results_sorted_by_target_count_desc(self, tmp_path):
        """When there are multiple multi-target peptides, they should be sorted."""
        parsed = SAMPLE_PARSED + [
            {
                "pdb_id": "4GHI",
                "peptide_chains": [{"chain_id": "G", "seq": "PPPPPPPP", "length": 8}],
                "protein_chains": [{"chain_id": "H", "seq": "AAAA...", "length": 100}],
                "interfaces": [
                    {"pep_chain": "G", "prot_chain": "H", "contact_count": 5}
                ],
            },
            {
                "pdb_id": "5JKL",
                "peptide_chains": [{"chain_id": "I", "seq": "PPPPPPPP", "length": 8}],
                "protein_chains": [{"chain_id": "J", "seq": "BBBB...", "length": 100}],
                "interfaces": [
                    {"pep_chain": "I", "prot_chain": "J", "contact_count": 5}
                ],
            },
        ]
        cluster_map = {
            **SAMPLE_CLUSTER,
            "4GHI_H": "cluster_003",
            "5JKL_J": "cluster_004",
        }
        config = {
            "analyzer": {
                "min_targets": 2,
                "min_peptide_length": 5,
                "strict_mode": False,
                "output_cache": str(tmp_path / "mt_peptides6.json"),
            }
        }
        result = find_multi_target_peptides(parsed, cluster_map, config)
        # ACDEFGHI: 2 targets, PPPPPPPP: 2 targets -> both multi-target
        # Both have 2 targets so order is arbitrary but should be consistent
        assert len(result) == 2
        for r in result:
            assert r["target_count"] == 2
        assert result[0]["promiscuity_rank"] == 1
        assert result[1]["promiscuity_rank"] == 2
