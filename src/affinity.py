"""Binding affinity extraction from PDB mmCIF files and supplementary databases."""

import json
import logging
import os
import re

logger = logging.getLogger(__name__)

# Patterns for affinity values in PDB remarks
KD_PATTERNS = [
    re.compile(r"Kd\s*[=:]\s*([\d.]+)\s*(nM|uM|µM|mM|pM|M)", re.IGNORECASE),
    re.compile(r"Ki\s*[=:]\s*([\d.]+)\s*(nM|uM|µM|mM|pM|M)", re.IGNORECASE),
    re.compile(r"IC50\s*[=:]\s*([\d.]+)\s*(nM|uM|µM|mM|pM|M)", re.IGNORECASE),
    re.compile(r"dissociation\s+constant\s*[=:]\s*([\d.]+)\s*(nM|uM|µM|mM|pM|M)", re.IGNORECASE),
    re.compile(r"binding\s+constant\s*[=:]\s*([\d.]+)\s*(nM|uM|µM|mM|pM|M)", re.IGNORECASE),
]


def extract_affinity_from_mmcif(filepath: str) -> list[dict]:
    """Extract binding affinity data from mmCIF remark fields.

    Args:
        filepath: path to .cif file

    Returns:
        list of dicts with keys: type (Kd/Ki/IC50), value, unit, raw_text
    """
    if not os.path.exists(filepath):
        return []

    try:
        with open(filepath, encoding="utf-8", errors="replace") as f:
            content = f.read()
    except Exception as e:
        logger.warning(f"Failed to read {filepath}: {e}")
        return []

    results = []
    for pattern in KD_PATTERNS:
        for match in pattern.finditer(content):
            raw = match.group(0)
            value = float(match.group(1))
            unit = match.group(2).replace("µM", "uM")
            # Determine type from pattern
            if "Kd" in raw or "dissociation" in raw.lower():
                aff_type = "Kd"
            elif "Ki" in raw:
                aff_type = "Ki"
            elif "IC50" in raw:
                aff_type = "IC50"
            else:
                aff_type = "unknown"
            results.append({
                "type": aff_type,
                "value": value,
                "unit": unit,
                "raw_text": raw,
            })

    return results


def annotate_affinities(
    multi_target_peptides: list,
    mmcif_dir: str,
    config: dict,
) -> list[dict]:
    """Annotate multi-target peptides with binding affinity data.

    Args:
        multi_target_peptides: list from analyzer.find_multi_target_peptides
        mmcif_dir: directory containing mmCIF files
        config: full config dict (uses affinity section)

    Returns:
        peptides list with added affinity field per target PDB
    """
    cache_path = config.get("affinity", {}).get("output_cache", "data/multi_target_peptides_affinity.json")
    if os.path.exists(cache_path):
        logger.info(f"Loading cached affinity-annotated peptides from {cache_path}")
        with open(cache_path) as f:
            return json.load(f)

    aff_cfg = config.get("affinity", {})
    extract_pdb = aff_cfg.get("extract_from_pdb", True)

    for peptide in multi_target_peptides:
        peptide["affinity_data"] = {}
        all_pdbs = set()
        for t in peptide.get("targets", []):
            all_pdbs.update(t.get("pdbs", []))

        for pdb_id in all_pdbs:
            peptide["affinity_data"][pdb_id] = []
            if extract_pdb:
                filepath = os.path.join(mmcif_dir, f"{pdb_id}.cif")
                affinities = extract_affinity_from_mmcif(filepath)
                peptide["affinity_data"][pdb_id].extend(affinities)

    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(multi_target_peptides, f, indent=2)
    logger.info(f"Annotated affinities for {len(multi_target_peptides)} peptides, cached to {cache_path}")
    return multi_target_peptides


def query_pdbbind(pdb_ids: list[str], index_path: str) -> dict[str, list[dict]]:
    """Query PDBbind index for binding affinity data.

    PDBbind index format (tab-separated):
    PDB_code resolution -logKd/Ki affinity_type measure_type

    Args:
        pdb_ids: list of PDB IDs (uppercase)
        index_path: path to PDBbind_index.txt or similar index file

    Returns:
        {pdb_id: [{"type": "Kd"/"Ki", "value": -logK, "unit": "pK", ...}]}
    """
    if not os.path.exists(index_path):
        logger.warning(f"PDBbind index not found: {index_path}")
        return {}

    results = {pid: [] for pid in pdb_ids}
    pdb_set = set(pdb_ids)

    try:
        with open(index_path) as f:
            for line in f:
                parts = line.strip().split()
                if len(parts) < 4:
                    continue
                pdb_id = parts[0]
                if pdb_id not in pdb_set:
                    continue
                try:
                    neg_log_k = float(parts[2])
                except ValueError:
                    continue
                aff_type = parts[3].replace("pKd", "Kd").replace("pKi", "Ki").replace("pIC50", "IC50")
                results[pdb_id].append({
                    "type": aff_type,
                    "value": neg_log_k,
                    "unit": "pK",
                    "source": "PDBbind",
                })
    except Exception as e:
        logger.error(f"Error reading PDBbind index: {e}")

    # Remove empty entries
    results = {k: v for k, v in results.items() if v}
    logger.info(f"PDBbind: found affinity for {len(results)}/{len(pdb_ids)} PDB IDs")
    return results


def query_binding_moad(pdb_ids: list[str]) -> dict[str, list[dict]]:
    """Query Binding MOAD for affinity data.

    Uses Binding MOAD's downloadable dataset (flat file).
    If the dataset is not available locally, returns empty.

    Args:
        pdb_ids: list of PDB IDs

    Returns:
        {pdb_id: [{"type": ..., "value": ..., "unit": ..., "source": "BindingMOAD"}]}
    """
    # Binding MOAD data is typically downloaded as a CSV/TSV file.
    # This implementation provides the query interface; user must supply the data file.
    moad_path = os.environ.get("BINDING_MOAD_PATH", "")
    if not moad_path or not os.path.exists(moad_path):
        logger.info("Binding MOAD data not found (set BINDING_MOAD_PATH env var)")
        return {}

    results = {pid: [] for pid in pdb_ids}
    pdb_set = set(pdb_ids)

    try:
        with open(moad_path) as f:
            header = f.readline()  # skip header
            for line in f:
                parts = line.strip().split(",")
                if len(parts) < 5:
                    continue
                pdb_id = parts[0].upper()
                if pdb_id not in pdb_set:
                    continue
                try:
                    value = float(parts[3])
                except (ValueError, IndexError):
                    continue
                unit = parts[4] if len(parts) > 4 else "uM"
                aff_type = parts[2] if len(parts) > 2 else "unknown"
                results[pdb_id].append({
                    "type": aff_type,
                    "value": value,
                    "unit": unit,
                    "source": "BindingMOAD",
                })
    except Exception as e:
        logger.error(f"Error reading Binding MOAD data: {e}")

    results = {k: v for k, v in results.items() if v}
    logger.info(f"Binding MOAD: found affinity for {len(results)}/{len(pdb_ids)} PDB IDs")
    return results


def enrich_affinities(multi_target_peptides: list, config: dict) -> list[dict]:
    """Enrich peptide affinity data from supplementary databases (PDBbind + Binding MOAD).

    This function should be called after annotate_affinities.

    Args:
        multi_target_peptides: list with affinity_data field already populated
        config: full config dict

    Returns:
        peptides with enriched affinity_data
    """
    aff_cfg = config.get("affinity", {})
    if not aff_cfg.get("supplement_from_pdbbind") and not aff_cfg.get("supplement_from_binding_moad"):
        return multi_target_peptides

    # Collect all unique PDB IDs
    all_pdbs = set()
    for peptide in multi_target_peptides:
        for t in peptide.get("targets", []):
            all_pdbs.update(t.get("pdbs", []))

    pdb_list = list(all_pdbs)

    # Query PDBbind
    if aff_cfg.get("supplement_from_pdbbind"):
        index_path = aff_cfg.get("pdbbind_index_path", "")
        if index_path:
            pdbbind_data = query_pdbbind(pdb_list, index_path)
            for peptide in multi_target_peptides:
                for pdb_id, aff_list in pdbbind_data.items():
                    if pdb_id in peptide.get("affinity_data", {}):
                        peptide["affinity_data"][pdb_id].extend(aff_list)
        else:
            logger.warning("PDBbind supplement enabled but pdbbind_index_path not set in config")

    # Query Binding MOAD
    if aff_cfg.get("supplement_from_binding_moad"):
        moad_data = query_binding_moad(pdb_list)
        for peptide in multi_target_peptides:
            for pdb_id, aff_list in moad_data.items():
                if pdb_id in peptide.get("affinity_data", {}):
                    peptide["affinity_data"][pdb_id].extend(aff_list)

    return multi_target_peptides
