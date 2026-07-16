"""Output file generation: JSON, CSV, FASTA, network, structures, summary report."""

import csv
import json
import logging
import os
import shutil
from datetime import datetime

logger = logging.getLogger(__name__)


def export_json(data: list, filepath: str) -> str:
    """Export data as JSON."""
    os.makedirs(os.path.dirname(filepath) or ".", exist_ok=True)
    with open(filepath, "w") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
    logger.info(f"Exported JSON to {filepath}")
    return filepath


def export_csv(data: list, filepath: str) -> str:
    """Export multi-target peptides as a flattened CSV.

    Rows are peptide-target pairs (one peptide with N targets -> N rows).
    """
    os.makedirs(os.path.dirname(filepath) or ".", exist_ok=True)
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "promiscuity_rank", "peptide_seq", "peptide_length",
            "target_count", "cluster_id", "target_pdbs",
            "affinity_data",
        ])
        for p in data:
            affinity_summary = "; ".join(
                f"{pdb}: {','.join(a.get('type','?') + '=' + str(a.get('value','?')) + a.get('unit','') for a in affs)}"
                for pdb, affs in p.get("affinity_data", {}).items() if affs
            )
            for t in p.get("targets", []):
                writer.writerow([
                    p.get("promiscuity_rank", ""),
                    p.get("peptide_seq", ""),
                    p.get("peptide_length", ""),
                    p.get("target_count", ""),
                    t.get("cluster_id", ""),
                    ";".join(t.get("pdbs", [])),
                    affinity_summary,
                ])
    logger.info(f"Exported CSV to {filepath}")
    return filepath


def export_fasta(data: list, filepath: str) -> str:
    """Export peptide sequences as FASTA."""
    os.makedirs(os.path.dirname(filepath) or ".", exist_ok=True)
    with open(filepath, "w") as f:
        for p in data:
            header = f">peptide_rank{p.get('promiscuity_rank','?')}_targets={p.get('target_count','?')}"
            f.write(f"{header}\n{p.get('peptide_seq', '')}\n")
    logger.info(f"Exported FASTA to {filepath}")
    return filepath


def export_network_csv(data: list, filepath: str) -> str:
    """Export peptide-target edge list for Cytoscape import."""
    os.makedirs(os.path.dirname(filepath) or ".", exist_ok=True)
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["source", "target", "source_type", "target_type", "num_pdbs"])
        for p in data:
            pep_seq = p.get("peptide_seq", "")
            for t in p.get("targets", []):
                writer.writerow([
                    pep_seq,
                    t.get("cluster_id", ""),
                    "peptide",
                    "target_cluster",
                    len(t.get("pdbs", [])),
                ])
    logger.info(f"Exported network CSV to {filepath}")
    return filepath


def copy_structures(data: list, mmcif_dir: str, output_dir: str) -> tuple[str, list[str]]:
    """Copy mmCIF files for multi-target peptide complexes.

    Args:
        data: multi-target peptide list
        mmcif_dir: source directory containing all mmCIF files
        output_dir: target directory for filtered structures

    Returns:
        (manifest_path, list_of_copied_paths)
    """
    os.makedirs(output_dir, exist_ok=True)
    copied = []
    manifest_rows = [["pdb_id", "peptide_seq", "cluster_ids", "affinity"]]

    seen_pdbs = {}
    for p in data:
        pep_seq = p.get("peptide_seq", "")
        affinity_str = "; ".join(
            f"{pdb}: {','.join(a.get('type','?') for a in affs)}"
            for pdb, affs in p.get("affinity_data", {}).items() if affs
        )
        for t in p.get("targets", []):
            for pdb_id in t.get("pdbs", []):
                cluster_id = t.get("cluster_id", "")
                key = (pdb_id, pep_seq)
                if key not in seen_pdbs:
                    seen_pdbs[key] = set()
                seen_pdbs[key].add(cluster_id)

    for (pdb_id, pep_seq), clusters in seen_pdbs.items():
        src = os.path.join(mmcif_dir, f"{pdb_id}.cif")
        dst = os.path.join(output_dir, f"{pdb_id}.cif")
        if os.path.exists(src) and not os.path.exists(dst):
            shutil.copy2(src, dst)
            copied.append(dst)
        elif not os.path.exists(src):
            logger.warning(f"Source mmCIF not found: {src}")

        manifest_rows.append([pdb_id, pep_seq[:15], ";".join(sorted(clusters)), ""])

    manifest_path = os.path.join(output_dir, "manifest.csv")
    with open(manifest_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerows(manifest_rows)

    logger.info(f"Copied {len(copied)} structures to {output_dir}, manifest at {manifest_path}")
    return manifest_path, copied


def generate_report(data: list, stats: dict, filepath: str) -> str:
    """Generate summary Markdown report.

    Args:
        data: multi-target peptide list
        stats: dict with keys: total_pdb_searched, total_peptide_protein_complexes,
               total_multi_target_peptides, total_protein_clusters
        filepath: output .md path

    Returns:
        filepath
    """
    os.makedirs(os.path.dirname(filepath) or ".", exist_ok=True)

    from collections import Counter

    target_degree_dist = Counter(p.get("target_count", 0) for p in data)
    length_dist = Counter(p.get("peptide_length", 0) for p in data)
    has_affinity = sum(
        1 for p in data
        if any(affs for affs in p.get("affinity_data", {}).values())
    )

    lines = [
        f"# Multi-Target Peptide Screening Report",
        f"",
        f"**Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        f"",
        f"## Summary Statistics",
        f"",
        f"| Metric | Value |",
        f"|--------|-------|",
        f"| PDB entries searched | {stats.get('total_pdb_searched', 'N/A')} |",
        f"| Peptide-protein complexes found | {stats.get('total_peptide_protein_complexes', 'N/A')} |",
        f"| Protein target clusters | {stats.get('total_protein_clusters', 'N/A')} |",
        f"| **Multi-target peptides identified** | **{len(data)}** |",
        f"| Peptides with affinity data | {has_affinity} ({100*has_affinity/max(1,len(data)):.1f}%) |",
        f"",
        f"## Target Degree Distribution",
        f"",
        f"| Targets | Count |",
        f"|---------|-------|",
    ]

    for k in sorted(target_degree_dist.keys()):
        lines.append(f"| {k} | {target_degree_dist[k]} |")

    lines += [
        f"",
        f"## Top Multi-Target Peptides",
        f"",
        f"| Rank | Sequence | Length | Targets |",
        f"|------|----------|--------|---------|",
    ]

    for p in data[:20]:
        lines.append(
            f"| {p.get('promiscuity_rank', '')} | "
            f"{p.get('peptide_seq', '')[:30]} | "
            f"{p.get('peptide_length', '')} | "
            f"{', '.join(t['cluster_id'] for t in p.get('targets', []))} |"
        )

    if len(data) > 20:
        lines.append(f"| ... | ... | ... | ... |")
        lines.append(f"| *({len(data)} total)* | | | |")

    lines += [
        f"",
        f"## Output Files",
        f"",
        f"- `multi_target_peptides.json` — Full structured data",
        f"- `multi_target_peptides.csv` — Flattened table",
        f"- `peptide_sequences.fasta` — Multi-target peptide sequences",
        f"- `peptide_target_network.csv` — Network edge list",
        f"- `structures/` — mmCIF files of complexes",
        f"- `figures/` — Visualization charts",
    ]

    content = "\n".join(lines)
    with open(filepath, "w") as f:
        f.write(content)

    logger.info(f"Generated report at {filepath}")
    return filepath


def run_report(data: list, mmcif_dir: str, output_dir: str, config: dict) -> str:
    """Full reporter pipeline: generate all output files.

    Args:
        data: multi-target peptide list (with affinity_data)
        mmcif_dir: source directory for mmCIF files
        output_dir: output base directory
        config: full config dict

    Returns:
        path to summary report
    """
    out_cfg = config.get("output", {})

    export_json(data, os.path.join(output_dir, out_cfg.get("json_filename", "multi_target_peptides.json")))
    export_csv(data, os.path.join(output_dir, out_cfg.get("csv_filename", "multi_target_peptides.csv")))
    export_fasta(data, os.path.join(output_dir, out_cfg.get("fasta_filename", "peptide_sequences.fasta")))
    export_network_csv(data, os.path.join(output_dir, out_cfg.get("network_filename", "peptide_target_network.csv")))

    struct_dir = os.path.join(output_dir, out_cfg.get("structures_subdir", "structures"))
    copy_structures(data, mmcif_dir, struct_dir)

    # Compile stats
    stats = {
        "total_pdb_searched": "N/A",  # filled by main pipeline
        "total_peptide_protein_complexes": "N/A",
        "total_multi_target_peptides": len(data),
        "total_protein_clusters": len(set(
            t["cluster_id"] for p in data for t in p.get("targets", [])
        )),
    }
    report_path = os.path.join(output_dir, out_cfg.get("report_filename", "summary_report.md"))
    generate_report(data, stats, report_path)

    return report_path
