"""Protein target clustering via MMseqs2 easy-cluster."""

import json
import logging
import os
import subprocess

logger = logging.getLogger(__name__)


def extract_protein_sequences(parsed_results: list) -> dict[str, str]:
    """Extract unique protein sequences from parsed results.

    Deduplication: identical sequences keep only the first entity_id encountered.

    Args:
        parsed_results: list of dicts from parser.process_all

    Returns:
        {entity_key: sequence} for unique sequences only
    """
    seen_seqs = set()
    result = {}
    for entry in parsed_results:
        for prot in entry.get("protein_chains", []):
            seq = prot.get("seq", "")
            if seq and seq not in seen_seqs:
                seen_seqs.add(seq)
                key = f"{entry['pdb_id']}_{prot['entity_id']}"
                result[key] = seq
    logger.info("Extracted %d unique protein sequences", len(result))
    return result


def run_mmseqs2(seq_map: dict[str, str], config: dict) -> dict[str, str]:
    """Run MMseqs2 easy-cluster on protein sequences.

    Args:
        seq_map: {entity_key: sequence}
        config: dict with seq_identity, coverage, cov_mode, tmp_dir

    Returns:
        {entity_key: cluster_id}
    """
    if not seq_map:
        return {}

    tmp_dir = config.get("tmp_dir", "data/mmseqs_tmp")
    os.makedirs(tmp_dir, exist_ok=True)

    # Write input FASTA
    fasta_path = os.path.join(tmp_dir, "proteins.fasta")
    with open(fasta_path, "w") as f:
        for key, seq in seq_map.items():
            f.write(f">{key}\n{seq}\n")

    # Run MMseqs2 easy-cluster
    out_prefix = os.path.join(tmp_dir, "cluster_out")
    seq_id = config.get("seq_identity", 0.30)
    cov = config.get("coverage", 0.80)
    cov_mode = config.get("cov_mode", 1)

    cmd = [
        "mmseqs",
        "easy-cluster",
        fasta_path,
        out_prefix,
        tmp_dir,
        "--min-seq-id",
        str(seq_id),
        "-c",
        str(cov),
        "--cov-mode",
        str(cov_mode),
    ]

    logger.info("Running MMseqs2: %s", " ".join(cmd))
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        logger.error("MMseqs2 failed: %s", e.stderr)
        raise
    except FileNotFoundError:
        raise RuntimeError(
            "MMseqs2 not found. Install with: conda install -c bioconda mmseqs2"
        ) from None

    # Parse cluster output (tsv: rep_id \t member_id)
    cluster_tsv = out_prefix + "_cluster.tsv"
    cluster_map = {}
    cluster_counter = 0
    with open(cluster_tsv) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                rep, member = parts[0], parts[1]
                if rep not in cluster_map:
                    cluster_map[rep] = f"cluster_{cluster_counter:04d}"
                    cluster_counter += 1
                cluster_map[member] = cluster_map[rep]

    # Assign cluster IDs to all input keys
    result = {}
    for key in seq_map:
        result[key] = cluster_map.get(key, f"singleton_{key}")

    logger.info("MMseqs2 produced %d clusters", len(set(result.values())))
    return result


def cluster_proteins(parsed_results: list, config: dict) -> dict[str, str]:
    """Full clustering pipeline: extract sequences -> cluster -> return map.

    Args:
        parsed_results: list from parser.process_all
        config: full config dict (uses cluster section)

    Returns:
        {entity_key: cluster_id} for all protein chains
    """
    cache_path = config.get("cluster", {}).get("output_cache", "data/cluster_map.json")
    if os.path.exists(cache_path):
        logger.info("Loading cached cluster map from %s", cache_path)
        with open(cache_path) as f:
            return json.load(f)

    seq_map = extract_protein_sequences(parsed_results)
    if not seq_map:
        logger.warning("No protein sequences to cluster")
        return {}

    cluster_cfg = config.get("cluster", {})
    cluster_map = run_mmseqs2(seq_map, cluster_cfg)

    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(cluster_map, f, indent=2)
    logger.info("Cached cluster map to %s", cache_path)
    return cluster_map
