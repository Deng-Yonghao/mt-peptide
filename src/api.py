"""RCSB PDB REST API — search and download peptide-protein complexes."""

import json
import logging
import os
import time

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
        entity_length_min: {protein_min},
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
    config = config.get("api", config)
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
            if attempt < 4:
                wait = 2 ** attempt
                logger.warning(f"RCSB search attempt {attempt + 1} failed: {e}. Retrying in {wait}s...")
                time.sleep(wait)
    logger.error("RCSB search failed after 5 attempts")
    return []


def download_mmcif(pdb_ids: list[str], output_dir: str, config: dict) -> list[str]:
    """Download mmCIF files for given PDB IDs. Skips already-downloaded files.

    Args:
        pdb_ids: list of PDB IDs
        output_dir: directory to save .cif files
        config: config dict (reserved for future per-download settings like timeout)

    Returns:
        list of paths to successfully downloaded files
    """
    os.makedirs(output_dir, exist_ok=True)
    downloaded = []

    for pdb_id in pdb_ids:
        filepath = os.path.join(output_dir, f"{pdb_id}.cif")
        if os.path.exists(filepath):
            logger.debug(f"{pdb_id}.cif already exists, skipping")
            downloaded.append(filepath)
            continue

        url = f"{RCSB_DATA_URL}/{pdb_id}.cif"
        success = False
        for attempt in range(5):
            try:
                resp = requests.get(url, timeout=60)
                resp.raise_for_status()
                with open(filepath, "wb") as f:
                    f.write(resp.content)
                logger.info(f"Downloaded {pdb_id}.cif")
                downloaded.append(filepath)
                success = True
                break
            except (requests.RequestException, OSError) as e:
                if attempt < 4:
                    wait = 2 ** attempt
                    logger.warning(f"Download {pdb_id} attempt {attempt + 1} failed: {e}. Retrying in {wait}s...")
                    time.sleep(wait)
        if not success:
            logger.error(f"Failed to download {pdb_id} after 5 attempts")

    return downloaded


def download_all(search_results: list, config: dict) -> list[str]:
    """Download mmCIF files for all PDB IDs in search results.

    Args:
        search_results: list of dicts with 'pdb_id' key
        config: full config dict (uses output.structures_subdir for download dir)

    Returns:
        list of downloaded file paths
    """
    pdb_ids = [r["pdb_id"] for r in search_results if r.get("pdb_id")]
    output_dir = os.path.join(
        config.get("output", {}).get("dir", "output"),
        config.get("output", {}).get("structures_subdir", "structures"),
    )
    batch_size = config.get("api", {}).get("batch_size", 100)
    all_downloaded = []

    for i in range(0, len(pdb_ids), batch_size):
        batch = pdb_ids[i : i + batch_size]
        logger.info(f"Downloading batch {i // batch_size + 1}: {len(batch)} structures")
        downloaded = download_mmcif(batch, output_dir, config)
        all_downloaded.extend(downloaded)

    return all_downloaded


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
    results = search_peptide_protein_complexes(config)
    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(results, f, indent=2)
    logger.info(f"Cached {len(results)} search results to {cache_path}")
    return results
