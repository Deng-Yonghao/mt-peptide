"""RCSB PDB REST API — search and download peptide-protein complexes."""

import json
import logging
import os
import time
from pathlib import Path

import requests

logger = logging.getLogger(__name__)

RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_DATA_URL = "https://files.rcsb.org/download"


def _build_graphql_query(config: dict) -> str:
    """Build GraphQL query for peptide-protein complexes."""
    peptide_max = config["peptide_max_length"]
    protein_min = config["protein_min_length"]
    methods = json.dumps(config["methods"])
    resolution_max = config["resolution_max"]

    query = f"""
    {{
      entries(query: {{
        type: "polymer",
        entity_type: "polymer",
        entity_polymer_type: "Polypeptide(L)",
        experimental_methods: {methods},
        resolution_max: {resolution_max},
        entity_length_min: {peptide_max + 1},
        return_type: "entry"
      }}) {{
        rcsb_id
        struct {{
          title
          pdbx_resolution
        }}
        rcsb_entry_info {{
          experimental_method
        }}
        polymer_entities {{
          entity_poly {{
            pdbx_seq_one_letter_code
            rcsb_entity_polymer_type
          }}
          rcsb_id
          rcsb_polymer_entity_length
        }}
      }}
    }}
    """
    return query


def _filter_peptide_protein_complexes(entries: list, config: dict) -> list:
    """Filter entries to those with both peptide (< max_len) and protein (>= min_len) chains."""
    peptide_max = config["peptide_max_length"]
    protein_min = config["protein_min_length"]
    results = []

    for entry in entries:
        chains = entry.get("polymer_entities", [])
        has_peptide = any(
            (c.get("rcsb_polymer_entity_length") or 0) <= peptide_max
            for c in chains
        )
        has_protein = any(
            (c.get("rcsb_polymer_entity_length") or 0) >= protein_min
            for c in chains
        )
        if has_peptide and has_protein:
            results.append({
                "pdb_id": entry["rcsb_id"],
                "title": (entry.get("struct") or {}).get("title", ""),
                "resolution": (entry.get("struct") or {}).get("pdbx_resolution"),
                "method": (entry.get("rcsb_entry_info") or {}).get("experimental_method", ""),
                "chains": [
                    {
                        "entity_id": c.get("rcsb_id", ""),
                        "seq": (c.get("entity_poly") or {}).get("pdbx_seq_one_letter_code", ""),
                        "length": c.get("rcsb_polymer_entity_length", 0),
                    }
                    for c in chains
                ],
            })
    return results


def search_peptide_protein_complexes(config: dict) -> list[dict]:
    """Search RCSB PDB for peptide-protein complexes via GraphQL.

    Args:
        config: dict with keys peptide_max_length, protein_min_length,
                resolution_max, methods

    Returns:
        list of dicts, each with pdb_id, title, resolution, method, chains
    """
    query = _build_graphql_query(config)
    for attempt in range(5):
        try:
            resp = requests.post(
                RCSB_SEARCH_URL,
                json={"query": query},
                headers={"Content-Type": "application/json"},
                timeout=120,
            )
            resp.raise_for_status()
            data = resp.json()
            entries = data.get("data", {}).get("entries", [])
            logger.info(f"RCSB search returned {len(entries)} entries")
            return _filter_peptide_protein_complexes(entries, config)
        except requests.RequestException as e:
            wait = 2 ** attempt
            logger.warning(f"RCSB search attempt {attempt + 1} failed: {e}. Retrying in {wait}s...")
            time.sleep(wait)
    logger.error("RCSB search failed after 5 attempts")
    return []


def load_or_search(config: dict) -> list[dict]:
    """Load cached search results or run a fresh search.

    Args:
        config: full config dict (must contain api.search_cache path)

    Returns:
        list of PDB entry dicts
    """
    cache_path = config.get("api", {}).get("search_cache", "data/search_results.json")
    if os.path.exists(cache_path):
        logger.info(f"Loading cached search results from {cache_path}")
        with open(cache_path) as f:
            return json.load(f)

    logger.info("Running fresh RCSB search...")
    results = search_peptide_protein_complexes(config.get("api", {}))
    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(results, f, indent=2)
    logger.info(f"Cached {len(results)} search results to {cache_path}")
    return results
