"""Chart and network visualization for multi-target peptide analysis."""

import logging
import os
from collections import Counter

import matplotlib

matplotlib.use("Agg")  # non-interactive backend for headless environments
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

logger = logging.getLogger(__name__)


def plot_target_degree_distribution(peptides: list, output_dir: str) -> str:
    """Bar chart: number of peptides per target count (2, 3, 4, ...).

    Args:
        peptides: list of multi-target peptide dicts
        output_dir: directory to save figure

    Returns:
        filepath to saved PNG
    """
    counts = Counter(p["target_count"] for p in peptides)
    labels = sorted(counts.keys())
    values = [counts[k] for k in labels]

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.bar(labels, values, color="#4A90D9", edgecolor="white")
    ax.set_xlabel("Number of Target Clusters", fontsize=12)
    ax.set_ylabel("Number of Peptides", fontsize=12)
    ax.set_title("Peptide Promiscuity Distribution", fontsize=14)
    ax.set_xticks(labels)
    for i, v in enumerate(values):
        ax.text(labels[i], v + max(values) * 0.02, str(v), ha="center", fontsize=10)

    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, "target_degree_distribution.png")
    fig.tight_layout()
    fig.savefig(filepath, dpi=150)
    plt.close(fig)
    logger.info(f"Saved target degree distribution to {filepath}")
    return filepath


def plot_length_vs_promiscuity(peptides: list, output_dir: str) -> str:
    """Scatter plot: peptide length vs number of targets.

    Args:
        peptides: list of multi-target peptide dicts
        output_dir: directory to save figure

    Returns:
        filepath to saved PNG
    """
    lengths = [p["peptide_length"] for p in peptides]
    target_counts = [p["target_count"] for p in peptides]

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.scatter(lengths, target_counts, alpha=0.6, c="#E76F51", edgecolors="white", s=80)
    ax.set_xlabel("Peptide Length (aa)", fontsize=12)
    ax.set_ylabel("Number of Target Clusters", fontsize=12)
    ax.set_title("Peptide Length vs Promiscuity", fontsize=14)

    # Trend line
    if len(lengths) > 1:
        z = np.polyfit(lengths, target_counts, 1)
        p = np.poly1d(z)
        x_line = np.linspace(min(lengths), max(lengths), 100)
        ax.plot(x_line, p(x_line), "--", color="#2A9D8F", alpha=0.7, label="Trend")

    ax.legend()
    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, "length_vs_promiscuity.png")
    fig.tight_layout()
    fig.savefig(filepath, dpi=150)
    plt.close(fig)
    logger.info(f"Saved length vs promiscuity to {filepath}")
    return filepath


def plot_target_network(peptides: list, output_dir: str) -> str:
    """Bipartite network graph: peptides connected to target clusters.

    Args:
        peptides: list of multi-target peptide dicts
        output_dir: directory to save figure

    Returns:
        filepath to saved PNG
    """
    G = nx.Graph()

    for p in peptides:
        pep_label = p.get("peptide_seq", "")[:10]
        G.add_node(pep_label, node_type="peptide")
        for t in p.get("targets", []):
            cluster_label = t.get("cluster_id", "")
            G.add_node(cluster_label, node_type="target")
            G.add_edge(pep_label, cluster_label)

    peptide_nodes = [n for n, d in G.nodes(data=True) if d.get("node_type") == "peptide"]
    target_nodes = [n for n, d in G.nodes(data=True) if d.get("node_type") == "target"]

    if not G.nodes():
        logger.warning("No data for network graph")
        return ""

    fig, ax = plt.subplots(figsize=(12, 8))
    pos = nx.spring_layout(G, seed=42, k=2)

    nx.draw_networkx_nodes(
        G, pos, nodelist=peptide_nodes, node_color="#4A90D9",
        node_size=400, label="Peptides", alpha=0.9, ax=ax,
    )
    nx.draw_networkx_nodes(
        G, pos, nodelist=target_nodes, node_color="#E76F51",
        node_size=300, label="Target Clusters", alpha=0.9, ax=ax,
    )
    nx.draw_networkx_edges(G, pos, alpha=0.3, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=7, ax=ax)

    ax.set_title("Peptide-Target Interaction Network", fontsize=14)
    ax.legend(scatterpoints=1)
    ax.axis("off")

    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, "peptide_target_network.png")
    fig.tight_layout()
    fig.savefig(filepath, dpi=150)
    plt.close(fig)
    logger.info(f"Saved target network to {filepath}")
    return filepath


def plot_affinity_distribution(peptides: list, output_dir: str) -> str:
    """Histogram of binding affinity values across all peptide-target pairs.

    Args:
        peptides: list of multi-target peptide dicts with affinity_data
        output_dir: directory to save figure

    Returns:
        filepath to saved PNG
    """
    values = []
    for p in peptides:
        for pdb_id, aff_list in p.get("affinity_data", {}).items():
            for aff in aff_list:
                values.append(aff.get("value", 0))

    if not values:
        logger.info("No affinity values to plot")
        return ""

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(values, bins=min(20, len(values)), color="#2A9D8F", edgecolor="white", alpha=0.8)
    ax.set_xlabel("Binding Affinity (-log Kd / pKd)", fontsize=12)
    ax.set_ylabel("Count", fontsize=12)
    ax.set_title("Binding Affinity Distribution", fontsize=14)

    os.makedirs(output_dir, exist_ok=True)
    filepath = os.path.join(output_dir, "affinity_distribution.png")
    fig.tight_layout()
    fig.savefig(filepath, dpi=150)
    plt.close(fig)
    logger.info(f"Saved affinity distribution to {filepath}")
    return filepath


def generate_all_figures(peptides: list, output_dir: str) -> list[str]:
    """Generate all visualization figures.

    Args:
        peptides: list of multi-target peptide dicts
        output_dir: directory to save figures

    Returns:
        list of filepaths created
    """
    files = []

    f = plot_target_degree_distribution(peptides, output_dir)
    if f:
        files.append(f)

    f = plot_length_vs_promiscuity(peptides, output_dir)
    if f:
        files.append(f)

    f = plot_target_network(peptides, output_dir)
    if f:
        files.append(f)

    f = plot_affinity_distribution(peptides, output_dir)
    if f:
        files.append(f)

    logger.info(f"Generated {len(files)} figures in {output_dir}")
    return files
