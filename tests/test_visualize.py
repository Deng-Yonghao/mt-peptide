"""Tests for visualization module (charts and network graph)."""

import os
import pytest
from src.visualize import (
    plot_target_degree_distribution,
    plot_length_vs_promiscuity,
    plot_target_network,
    generate_all_figures,
)

SAMPLE_PEPTIDES = [
    {
        "peptide_seq": "ACDEFGHI",
        "peptide_length": 8,
        "target_count": 3,
        "targets": [
            {"cluster_id": "c001", "pdbs": ["1ABC"]},
            {"cluster_id": "c002", "pdbs": ["2XYZ"]},
            {"cluster_id": "c003", "pdbs": ["3DEF"]},
        ],
    },
    {
        "peptide_seq": "KLMNOPQR",
        "peptide_length": 8,
        "target_count": 2,
        "targets": [
            {"cluster_id": "c001", "pdbs": ["4GHI"]},
            {"cluster_id": "c004", "pdbs": ["5JKL"]},
        ],
    },
    {
        "peptide_seq": "STUVWXYZABCDEF",
        "peptide_length": 14,
        "target_count": 2,
        "targets": [
            {"cluster_id": "c005", "pdbs": ["6MNO"]},
            {"cluster_id": "c006", "pdbs": ["7PQR"]},
        ],
    },
]


class TestPlotTargetDegreeDistribution:
    def test_creates_bar_chart(self, tmp_path):
        output_dir = str(tmp_path)
        filepath = plot_target_degree_distribution(SAMPLE_PEPTIDES, output_dir)
        assert os.path.exists(filepath)
        assert filepath.endswith(".png")


class TestPlotLengthVsPromiscuity:
    def test_creates_scatter_plot(self, tmp_path):
        output_dir = str(tmp_path)
        filepath = plot_length_vs_promiscuity(SAMPLE_PEPTIDES, output_dir)
        assert os.path.exists(filepath)
        assert filepath.endswith(".png")


class TestPlotTargetNetwork:
    def test_creates_network_graph(self, tmp_path):
        output_dir = str(tmp_path)
        filepath = plot_target_network(SAMPLE_PEPTIDES, output_dir)
        assert os.path.exists(filepath)
        assert filepath.endswith(".png")


class TestGenerateAllFigures:
    def test_creates_all_figures(self, tmp_path):
        output_dir = str(tmp_path)
        files = generate_all_figures(SAMPLE_PEPTIDES, output_dir)
        assert len(files) >= 3
        for f in files:
            assert os.path.exists(f)
