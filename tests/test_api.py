"""Tests for RCSB PDB search API module."""

import json
import os
import pytest
import requests
from unittest.mock import patch, Mock
from src.api import (
    search_peptide_protein_complexes,
    load_or_search,
    download_mmcif,
    download_all,
)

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
            assert mock_post.call_count == 5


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


class TestDownloadMmcif:
    def test_downloads_files_to_output_dir(self, tmp_path):
        with patch("src.api.requests.get") as mock_get:
            mock_get.return_value = Mock(
                status_code=200,
                content=b"data_test_cif_content",
                raise_for_status=lambda: None,
            )
            config = {"api": {"batch_size": 100}}
            result = download_mmcif(["1ABC"], str(tmp_path), config)
            assert len(result) == 1
            assert os.path.exists(result[0])
            assert result[0].endswith("1ABC.cif")

    def test_skips_existing_files(self, tmp_path):
        existing = tmp_path / "1ABC.cif"
        existing.write_text("existing")
        with patch("src.api.requests.get") as mock_get:
            result = download_mmcif(["1ABC"], str(tmp_path), {})
            assert len(result) == 1
            mock_get.assert_not_called()


class TestDownloadAll:
    def test_batches_pdb_ids_and_aggregates_results(self, tmp_path):
        """download_all batches PDB IDs and aggregates results from download_mmcif."""
        results = [{"pdb_id": "1ABC"}, {"pdb_id": "2XYZ"}, {"pdb_id": "3DEF"}]
        config = {
            "output": {"dir": str(tmp_path), "structures_subdir": "structures"},
            "api": {"batch_size": 2},
        }
        with patch("src.api.download_mmcif") as mock_download:
            mock_download.side_effect = [
                [str(tmp_path / "structures" / "1ABC.cif"), str(tmp_path / "structures" / "2XYZ.cif")],
                [str(tmp_path / "structures" / "3DEF.cif")],
            ]
            downloaded = download_all(results, config)
            assert len(downloaded) == 3
            # Should be called twice: batch 0-2 and batch 2-3
            assert mock_download.call_count == 2
            # First call gets ["1ABC", "2XYZ"], second gets ["3DEF"]
            first_batch = mock_download.call_args_list[0][0][0]
            second_batch = mock_download.call_args_list[1][0][0]
            assert first_batch == ["1ABC", "2XYZ"]
            assert second_batch == ["3DEF"]

    def test_skips_entries_without_pdb_id(self):
        """download_all silently skips entries that lack a pdb_id key."""
        results = [{"pdb_id": "1ABC"}, {"foo": "bar"}, {"pdb_id": "2XYZ"}]
        config = {
            "output": {"dir": "/tmp", "structures_subdir": "structures"},
            "api": {"batch_size": 100},
        }
        with patch("src.api.download_mmcif", return_value=["/tmp/structures/1ABC.cif"]) as mock_download:
            downloaded = download_all(results, config)
            # download_mmcif should be called with only ["1ABC", "2XYZ"] (no None)
            expected_args = mock_download.call_args[0]
            assert expected_args[0] == ["1ABC", "2XYZ"]  # PDB IDs, None skipped
            assert expected_args[1] == os.path.join("/tmp", "structures")
            assert expected_args[2] == config  # config passed through
