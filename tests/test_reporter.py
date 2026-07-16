"""Tests for reporter module (JSON, CSV, FASTA, network, structures, report)."""

import os
import json
import pytest
from src.reporter import (
    export_json,
    export_csv,
    export_fasta,
    export_network_csv,
    copy_structures,
    generate_report,
    run_report,
)

SAMPLE_PEPTIDES = [
    {
        "peptide_seq": "ACDEFGHI",
        "peptide_length": 8,
        "target_count": 2,
        "promiscuity_rank": 1,
        "targets": [
            {"cluster_id": "c001", "pdbs": ["1ABC"], "representative_seq": "MKT..."},
            {"cluster_id": "c002", "pdbs": ["2XYZ"], "representative_seq": "QRS..."},
        ],
    },
]


class TestExportJson:
    def test_writes_valid_json(self, tmp_path):
        filepath = str(tmp_path / "test.json")
        result = export_json(SAMPLE_PEPTIDES, filepath)
        assert os.path.exists(result)
        with open(result) as f:
            data = json.load(f)
        assert len(data) == 1
        assert data[0]["peptide_seq"] == "ACDEFGHI"


class TestExportCsv:
    def test_writes_flat_csv(self, tmp_path):
        filepath = str(tmp_path / "test.csv")
        result = export_csv(SAMPLE_PEPTIDES, filepath)
        assert os.path.exists(result)
        with open(result) as f:
            header = f.readline()
        assert "peptide_seq" in header


class TestExportFasta:
    def test_writes_fasta_format(self, tmp_path):
        filepath = str(tmp_path / "test.fasta")
        result = export_fasta(SAMPLE_PEPTIDES, filepath)
        assert os.path.exists(result)
        with open(result) as f:
            content = f.read()
        assert content.startswith(">")
        assert "ACDEFGHI" in content


class TestExportNetworkCsv:
    def test_writes_edge_list(self, tmp_path):
        filepath = str(tmp_path / "network.csv")
        result = export_network_csv(SAMPLE_PEPTIDES, filepath)
        assert os.path.exists(result)
        with open(result) as f:
            header = f.readline()
        assert "source" in header and "target" in header


class TestCopyStructures:
    def test_copies_mmcif_files(self, tmp_path):
        mmcif_dir = str(tmp_path / "mmcif_src")
        output_dir = str(tmp_path / "structures_out")
        os.makedirs(mmcif_dir, exist_ok=True)
        # Create a dummy mmCIF file
        src_file = os.path.join(mmcif_dir, "1ABC.cif")
        with open(src_file, "w") as f:
            f.write("dummy mmCIF content")

        manifest_path, copied = copy_structures(SAMPLE_PEPTIDES, mmcif_dir, output_dir)
        assert os.path.exists(manifest_path)
        assert len(copied) >= 1
        assert os.path.exists(os.path.join(output_dir, "1ABC.cif"))


class TestGenerateReport:
    def test_writes_markdown_report(self, tmp_path):
        filepath = str(tmp_path / "report.md")
        stats = {
            "total_pdb_searched": 1000,
            "total_peptide_protein_complexes": 500,
            "total_multi_target_peptides": 25,
            "total_protein_clusters": 40,
        }
        result = generate_report(SAMPLE_PEPTIDES, stats, filepath)
        assert os.path.exists(result)
        with open(result) as f:
            content = f.read()
        assert "Multi-Target Peptide" in content
        assert "1000" in content  # total_pdb_searched
        assert "ACDEFGHI" in content


class TestRunReport:
    def test_full_pipeline(self, tmp_path):
        mmcif_dir = str(tmp_path / "mmcif_src")
        output_dir = str(tmp_path / "output")
        os.makedirs(mmcif_dir, exist_ok=True)
        src_file = os.path.join(mmcif_dir, "1ABC.cif")
        with open(src_file, "w") as f:
            f.write("dummy")

        config = {"output": {}}
        report_path = run_report(SAMPLE_PEPTIDES, mmcif_dir, output_dir, config)
        assert os.path.exists(report_path)
        assert os.path.exists(os.path.join(output_dir, "multi_target_peptides.json"))
        assert os.path.exists(os.path.join(output_dir, "multi_target_peptides.csv"))
        assert os.path.exists(os.path.join(output_dir, "peptide_sequences.fasta"))
        assert os.path.exists(os.path.join(output_dir, "peptide_target_network.csv"))
        assert os.path.exists(os.path.join(output_dir, "structures"))
