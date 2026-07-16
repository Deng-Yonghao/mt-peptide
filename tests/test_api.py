"""Tests for RCSB PDB search API module."""

import json
import pytest
import requests
from unittest.mock import patch, Mock
from src.api import search_peptide_protein_complexes, load_or_search

SAMPLE_RESPONSE = {
    "data": {
        "entries": [
            {
                "rcsb_id": "1ABC",
                "struct": {"title": "Test complex", "pdbx_resolution": 2.1},
                "rcsb_entry_info": {"experimental_method": "X-RAY"},
                "polymer_entities": [
                    {
                        "entity_poly": {
                            "pdbx_seq_one_letter_code": "ACDEFGHIKL",
                            "rcsb_entity_polymer_type": "Polypeptide(L)"
                        },
                        "rcsb_id": "1ABC_1",
                        "rcsb_polymer_entity_length": 10
                    },
                    {
                        "entity_poly": {
                            "pdbx_seq_one_letter_code": "MKTPLSRDEF",
                            "rcsb_entity_polymer_type": "Polypeptide(L)"
                        },
                        "rcsb_id": "1ABC_2",
                        "rcsb_polymer_entity_length": 150
                    }
                ]
            }
        ]
    }
}


class TestSearchPeptideProteinComplexes:
    def test_returns_list_of_entries(self):
        with patch("src.api.requests.post") as mock_post:
            mock_post.return_value = Mock(
                status_code=200,
                json=lambda: SAMPLE_RESPONSE
            )
            config = {
                "api": {
                    "peptide_max_length": 29,
                    "protein_min_length": 30,
                    "resolution_max": 3.0,
                    "methods": ["X-RAY", "ELECTRON_MICROSCOPY"]
                }
            }
            results = search_peptide_protein_complexes(config)
            assert isinstance(results, list)
            assert len(results) > 0
            entry = results[0]
            assert entry["pdb_id"] == "1ABC"
            assert entry["resolution"] == 2.1
            assert "chains" in entry

    def test_no_matching_complexes_returns_empty_list(self):
        """If no entry has both peptide and protein chains, return empty list."""
        sample = {
            "data": {
                "entries": [
                    {
                        "rcsb_id": "2XYZ",
                        "struct": {"title": "Only protein", "pdbx_resolution": 1.5},
                        "rcsb_entry_info": {"experimental_method": "X-RAY"},
                        "polymer_entities": [
                            {
                                "entity_poly": {
                                    "pdbx_seq_one_letter_code": "MKTPLSRDEFABCDEFGHIJ",
                                    "rcsb_entity_polymer_type": "Polypeptide(L)"
                                },
                                "rcsb_id": "2XYZ_1",
                                "rcsb_polymer_entity_length": 150
                            }
                        ]
                    }
                ]
            }
        }
        with patch("src.api.requests.post") as mock_post:
            mock_post.return_value = Mock(
                status_code=200,
                json=lambda: sample
            )
            config = {
                "api": {
                    "peptide_max_length": 29,
                    "protein_min_length": 30,
                    "resolution_max": 3.0,
                    "methods": ["X-RAY", "ELECTRON_MICROSCOPY"]
                }
            }
            results = search_peptide_protein_complexes(config)
            assert results == []

    def test_api_failure_returns_empty_list(self):
        """When the API call fails after retries, return empty list."""
        with patch("src.api.requests.post") as mock_post, patch("src.api.time.sleep"):
            mock_post.return_value = Mock(
                status_code=500,
                json=lambda: {},
                raise_for_status=Mock(side_effect=requests.exceptions.HTTPError("Server error"))
            )
            config = {
                "api": {
                    "peptide_max_length": 29,
                    "protein_min_length": 30,
                    "resolution_max": 3.0,
                    "methods": ["X-RAY"]
                }
            }
            results = search_peptide_protein_complexes(config)
            assert results == []
            assert mock_post.call_count >= 2


class TestLoadOrSearch:
    def test_loads_from_cache_when_exists(self, tmp_path):
        """load_or_search reads from cache file if present."""
        cache_dir = tmp_path / "data"
        cache_dir.mkdir(parents=True)
        cache_path = cache_dir / "search_results.json"
        cached_data = [{"pdb_id": "1ABC", "title": "Cached entry"}]
        cache_path.write_text(json.dumps(cached_data))

        config = {"api": {"search_cache": str(cache_path)}}
        results = load_or_search(config)
        assert results == cached_data

    def test_searches_when_no_cache(self, tmp_path):
        """load_or_search calls search_peptide_protein_complexes if cache does not exist."""
        cache_path = tmp_path / "data" / "search_results.json"
        config = {"api": {"search_cache": str(cache_path)}}

        mock_results = [{"pdb_id": "1ABC", "title": "Fresh entry"}]
        with patch("src.api.search_peptide_protein_complexes", return_value=mock_results) as mock_search:
            results = load_or_search(config)
            assert results == mock_results
            mock_search.assert_called_once_with(config)
            # Verify cache file was written
            assert cache_path.exists()
            written = json.loads(cache_path.read_text())
            assert written == mock_results
