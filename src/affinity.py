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
