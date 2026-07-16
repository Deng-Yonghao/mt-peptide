"""Multi-target peptide identification from parsed structures and cluster maps."""

import json
import logging
import os
from collections import defaultdict

logger = logging.getLogger(__name__)


def build_peptide_target_map(
    parsed_results: list,
    cluster_map: dict,
) -> dict[str, set[str]]:
    """Build a mapping from each peptide sequence to the set of target clusters it contacts.

    Only considers interfaces with contact_count > 0.

    Args:
        parsed_results: list of dicts from parser.process_all
        cluster_map: {entity_key: cluster_id} from cluster.cluster_proteins

    Returns:
        {peptide_seq: {cluster_id, ...}}
    """
    pep_to_clusters = defaultdict(set)

    for entry in parsed_results:
        pdb_id = entry["pdb_id"]
        for pep in entry.get("peptide_chains", []):
            pep_seq = pep.get("seq", "")
            if not pep_seq:
                continue
            # Find interfaces involving this peptide chain
            for iface in entry.get("interfaces", []):
                if iface.get("pep_chain") != pep["chain_id"]:
                    continue
                if _get_contact_count(iface) == 0:
                    continue
                prot_chain = iface["prot_chain"]
                # Build key: try entity_id first, fall back to chain_id
                prot_key = f"{pdb_id}_{prot_chain}"
                for prot in entry.get("protein_chains", []):
                    if prot["chain_id"] == prot_chain:
                        eid = prot.get("entity_id", prot_chain)
                        prot_key = f"{pdb_id}_{eid}"
                        break
                cluster_id = cluster_map.get(prot_key)
                if cluster_id:
                    pep_to_clusters[pep_seq].add(cluster_id)

    return dict(pep_to_clusters)


def strict_mode_filter(
    pep_target_map: dict[str, set[str]],
    parsed_results: list,
    cluster_map: dict,
) -> dict[str, set[str]]:
    """Apply strict mode validation: cross-PDB evidence check.

    Rebuilds (peptide_seq, cluster_id) -> set of PDB IDs from raw parsed_results
    to verify that each peptide's target clusters collectively span at least 2
    different PDB entries. Removes any peptide that lacks cross-PDB evidence.

    Args:
        pep_target_map: {peptide_seq: {cluster_ids}}
        parsed_results: from parser.process_all
        cluster_map: from cluster.cluster_proteins

    Returns:
        filtered {peptide_seq: {cluster_ids}} with only cross-PDB-backed entries
    """
    # Build (peptide_seq, cluster_id) -> set of PDB IDs from raw evidence
    pep_cluster_pdbs = _build_evidence_map(parsed_results, cluster_map)

    # Keep only peptides whose target clusters span >=2 different PDB entries
    filtered = {}
    for pep_seq, clusters in pep_target_map.items():
        valid = set()
        all_pdbs = set()
        for cid in clusters:
            pdbs = pep_cluster_pdbs.get((pep_seq, cid), set())
            if pdbs:
                valid.add(cid)
                all_pdbs.update(pdbs)
        if valid and len(all_pdbs) >= 2:
            filtered[pep_seq] = valid

    return filtered


def _build_evidence_map(
    parsed_results: list,
    cluster_map: dict,
) -> dict[tuple[str, str], set[str]]:
    """Build (peptide_seq, cluster_id) -> set of PDB IDs from parsed data.

    Args:
        parsed_results: list from parser.process_all
        cluster_map: {entity_key: cluster_id}

    Returns:
        {(peptide_seq, cluster_id): {pdb_id, ...}}
    """
    evidence = defaultdict(set)

    for entry in parsed_results:
        pdb_id = entry["pdb_id"]
        for pep in entry.get("peptide_chains", []):
            pep_seq = pep.get("seq", "")
            if not pep_seq:
                continue
            for iface in entry.get("interfaces", []):
                if iface.get("pep_chain") != pep["chain_id"]:
                    continue
                if _get_contact_count(iface) == 0:
                    continue
                for prot in entry.get("protein_chains", []):
                    if prot["chain_id"] == iface["prot_chain"]:
                        eid = prot.get("entity_id", prot["chain_id"])
                        prot_key = f"{pdb_id}_{eid}"
                        cluster_id = cluster_map.get(prot_key)
                        if cluster_id:
                            evidence[(pep_seq, cluster_id)].add(pdb_id)
                        break

    return dict(evidence)


def _get_contact_count(iface: dict) -> int:
    """Get the contact count from an interface dict, supporting both field names.

    Supports 'contact_count' (used by analyzer) and 'unique_atom_contacts'
    (produced by parser.detect_interfaces).

    Args:
        iface: interface dict

    Returns:
        contact count (int)
    """
    if "contact_count" in iface:
        return iface["contact_count"]
    return iface.get("unique_atom_contacts", 0)


def find_multi_target_peptides(
    parsed_results: list,
    cluster_map: dict,
    config: dict,
) -> list[dict]:
    """Identify peptides that bind to multiple target clusters.

    Full pipeline:
    1. Build peptide-to-target-cluster map
    2. Optionally apply strict mode filter
    3. Filter by min_targets and min_peptide_length
    4. Build detailed result dicts
    5. Sort by target_count descending, assign promiscuity_rank
    6. Cache results to disk

    Args:
        parsed_results: list from parser.process_all
        cluster_map: {entity_key: cluster_id} from cluster.cluster_proteins
        config: full config dict (uses analyzer section)

    Returns:
        list of multi-target peptide dicts (spec JSON schema), sorted by target_count desc
    """
    analyzer_cfg = config.get("analyzer", {})
    cache_path = analyzer_cfg.get("output_cache", "data/multi_target_peptides.json")

    # Check cache
    if os.path.exists(cache_path):
        logger.info("Loading cached multi-target peptides from %s", cache_path)
        with open(cache_path) as f:
            return json.load(f)

    min_targets = analyzer_cfg.get("min_targets", 2)
    min_pep_len = analyzer_cfg.get("min_peptide_length", 5)
    strict = analyzer_cfg.get("strict_mode", True)

    # Step 1: build peptide -> cluster map
    pep_target_map = build_peptide_target_map(parsed_results, cluster_map)

    # Step 2: apply strict mode filter (validates evidence)
    if strict:
        pep_target_map = strict_mode_filter(pep_target_map, parsed_results, cluster_map)

    # Step 3: build detailed evidence index for result construction
    pep_details = _build_peptide_details(parsed_results, cluster_map)

    # Step 4-6: build results, filter, sort, rank
    results = _build_results(pep_target_map, pep_details, parsed_results, min_targets, min_pep_len)

    # Cache results
    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(results, f, indent=2)
    logger.info("Found %d multi-target peptides, cached to %s", len(results), cache_path)

    return results


def _build_peptide_details(
    parsed_results: list,
    cluster_map: dict,
) -> dict:
    """Build detailed evidence index for each peptide.

    Args:
        parsed_results: list from parser.process_all
        cluster_map: {entity_key: cluster_id}

    Returns:
        {peptide_seq: {pdbs: {pdb_ids}, targets: {cluster_id: {pdbs, prot_chains}}}}
    """
    details = defaultdict(
        lambda: {
            "pdbs": set(),
            "targets": defaultdict(lambda: {"pdbs": set(), "prot_chains": []}),
        }
    )

    for entry in parsed_results:
        pdb_id = entry["pdb_id"]
        for pep in entry.get("peptide_chains", []):
            pep_seq = pep.get("seq", "")
            if not pep_seq:
                continue
            details[pep_seq]["pdbs"].add(pdb_id)
            for iface in entry.get("interfaces", []):
                if iface.get("pep_chain") != pep["chain_id"]:
                    continue
                if _get_contact_count(iface) == 0:
                    continue
                for prot in entry.get("protein_chains", []):
                    if prot["chain_id"] == iface["prot_chain"]:
                        eid = prot.get("entity_id", prot["chain_id"])
                        prot_key = f"{pdb_id}_{eid}"
                        cluster_id = cluster_map.get(prot_key, f"unknown_{prot_key}")
                        details[pep_seq]["targets"][cluster_id]["pdbs"].add(pdb_id)
                        details[pep_seq]["targets"][cluster_id]["prot_chains"].append(prot_key)
                        break

    return dict(details)


def _get_representative_seq(
    prot_key: str,
    parsed_results: list,
) -> str:
    """Get a representative (truncated) protein sequence for a given key.

    Args:
        prot_key: entity key like "1ABC_2"
        parsed_results: list from parser.process_all

    Returns:
        truncated sequence string (first 30 chars + "..." if longer)
    """
    for entry in parsed_results:
        for prot in entry.get("protein_chains", []):
            eid = prot.get("entity_id", prot["chain_id"])
            pk = f"{entry['pdb_id']}_{eid}"
            if pk == prot_key:
                seq = prot.get("seq", "")
                if len(seq) > 30:
                    return seq[:30] + "..."
                return seq
    return ""


def _build_results(
    pep_target_map: dict[str, set[str]],
    pep_details: dict,
    parsed_results: list,
    min_targets: int,
    min_pep_len: int,
) -> list[dict]:
    """Build final result list from filtered peptide target map.

    Args:
        pep_target_map: {peptide_seq: {cluster_ids}}
        pep_details: evidence details from _build_peptide_details
        parsed_results: list from parser.process_all
        min_targets: minimum number of targets to qualify
        min_pep_len: minimum peptide length to include

    Returns:
        sorted list of result dicts
    """
    results = []

    for pep_seq, clusters in pep_target_map.items():
        if len(pep_seq) < min_pep_len:
            continue
        if len(clusters) < min_targets:
            continue

        detail = pep_details.get(pep_seq, {})
        targets_list = []

        for cid in sorted(clusters):
            t = detail.get("targets", {}).get(cid, {})
            # Get representative sequence from first prot_chain
            prot_chains = t.get("prot_chains", [])
            rep_seq = ""
            if prot_chains:
                rep_seq = _get_representative_seq(prot_chains[0], parsed_results)

            targets_list.append({
                "cluster_id": cid,
                "pdbs": sorted(t.get("pdbs", [])),
                "representative_seq": rep_seq,
            })

        results.append({
            "peptide_seq": pep_seq,
            "peptide_length": len(pep_seq),
            "target_count": len(clusters),
            "targets": targets_list,
        })

    # Sort by target_count descending, then by peptide_seq for stability
    results.sort(key=lambda x: (-x["target_count"], x["peptide_seq"]))

    # Assign promiscuity rank
    for i, r in enumerate(results):
        r["promiscuity_rank"] = i + 1

    return results
