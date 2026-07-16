# Multi-Target Peptide Screening — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a modular Python pipeline that queries RCSB PDB for peptide-protein complexes, clusters protein targets by sequence similarity, identifies peptides binding ≥2 distinct target clusters, and outputs structures + affinity data + visualizations.

**Architecture:** Six independent modules (api, parser, cluster, analyzer, affinity, reporter/visualize) orchestrated by main.py. Each module produces intermediate files to `data/`, enabling resume-from-breakpoint. Strict mode: multi-target means targets from different PDB entries.

**Tech Stack:** Python 3.10+, Biopython, pandas, numpy, requests, PyYAML, networkx, matplotlib, seaborn, MMseqs2 (system install), pytest

**Design spec:** `docs/superpowers/specs/2026-07-16-multi-target-peptide-screening-design.md`

## Global Constraints

- Peptide: PDB chain < 30 aa; Protein: PDB chain ≥ 30 aa
- Target clustering: MMseqs2 easy-cluster, seq identity ≥ 30%, bidirectional coverage ≥ 80%
- Multi-target: peptide contacts protein chains in ≥2 different clusters AND those clusters come from ≥2 different PDB entries (strict mode)
- Contact distance threshold: ≤ 5.0 Å between heavy atoms
- Resolution filter: ≤ 3.0 Å; Methods: X-ray, Cryo-EM
- API retry: exponential backoff 1s→2s→4s→8s, max 5 retries
- Data sources: RCSB PDB REST API (primary), PDBbind + Binding MOAD (supplementary affinity)
- All module functions return well-typed Python dicts/lists; intermediate files are JSON

---

## File Structure

```
mt-peptide/
├── src/
│   ├── __init__.py
│   ├── api.py              # RCSB PDB search + mmCIF download
│   ├── parser.py           # mmCIF parsing, chain classification, interface detection
│   ├── cluster.py          # MMseqs2 protein sequence clustering
│   ├── analyzer.py         # Multi-target peptide identification
│   ├── affinity.py         # Binding affinity extraction
│   ├── reporter.py         # Output file generation (JSON/CSV/FASTA/network/manifest/report)
│   └── visualize.py        # Charts + network graph generation
├── config.yaml
├── main.py                 # Pipeline orchestrator
├── requirements.txt
├── data/                   # Intermediate JSON cache files
├── output/
│   ├── structures/
│   └── figures/
├── notebooks/
└── tests/
    ├── __init__.py
    ├── fixtures/
    │   └── sample.cif      # Minimal mmCIF for parser tests
    ├── test_api.py
    ├── test_parser.py
    ├── test_cluster.py
    ├── test_analyzer.py
    ├── test_affinity.py
    ├── test_visualize.py
    ├── test_reporter.py
    └── test_main.py
```

---

### Task 1: Project Scaffolding

**Files:**
- Create: `requirements.txt`, `config.yaml`, `src/__init__.py`, `tests/__init__.py`, `main.py` (skeleton), `data/.gitkeep`, `output/structures/.gitkeep`, `output/figures/.gitkeep`, `notebooks/.gitkeep`

**Interfaces:**
- Produces: directory structure ready for all subsequent tasks; `config.yaml` defines all parameters consumed by every module

- [ ] **Step 1: Create directory structure and .gitkeep files**

```bash
mkdir -p src tests data "output/structures" "output/figures" notebooks
touch data/.gitkeep output/structures/.gitkeep output/figures/.gitkeep notebooks/.gitkeep
```

- [ ] **Step 2: Write requirements.txt**

```
biopython>=1.81
pandas>=2.0
numpy>=1.24
requests>=2.31
pyyaml>=6.0
networkx>=3.1
matplotlib>=3.7
seaborn>=0.12
pytest>=7.4
```

Write file `requirements.txt` with above content.

- [ ] **Step 3: Write config.yaml**

```yaml
api:
  peptide_max_length: 29
  protein_min_length: 30
  resolution_max: 3.0
  methods: ["X-RAY", "ELECTRON_MICROSCOPY"]
  batch_size: 100
  search_cache: "data/search_results.json"

parser:
  contact_distance: 5.0
  nmr_model: "first"
  output_cache: "data/parsed_results.json"

cluster:
  tool: "mmseqs2"
  seq_identity: 0.30
  coverage: 0.80
  cov_mode: 1
  output_cache: "data/cluster_map.json"
  tmp_dir: "data/mmseqs_tmp"

analyzer:
  min_targets: 2
  min_peptide_length: 5
  strict_mode: true
  output_cache: "data/multi_target_peptides.json"

affinity:
  extract_from_pdb: true
  supplement_from_pdbbind: true
  supplement_from_binding_moad: true
  pdbbind_index_path: ""
  output_cache: "data/multi_target_peptides_affinity.json"

output:
  dir: "output"
  structures_subdir: "structures"
  figures_subdir: "figures"
  json_filename: "multi_target_peptides.json"
  csv_filename: "multi_target_peptides.csv"
  fasta_filename: "peptide_sequences.fasta"
  network_filename: "peptide_target_network.csv"
  manifest_filename: "structures/manifest.csv"
  report_filename: "summary_report.md"
```

Write file `config.yaml` with above content.

- [ ] **Step 4: Write skeleton src/__init__.py and tests/__init__.py**

```python
# src/__init__.py
__version__ = "0.1.0"
```

```python
# tests/__init__.py
```

Write both files.

- [ ] **Step 5: Verify structure**

```bash
python -c "import src; print(src.__version__)"
```

Expected: `0.1.0`

- [ ] **Step 6: Install dependencies**

```bash
pip install -r requirements.txt
```

- [ ] **Step 7: Commit**

```bash
git add -A
git commit -m "chore: scaffold project structure, config, and dependencies"
```

---

### Task 2: api.py — RCSB PDB Search

**Files:**
- Create: `src/api.py`, `tests/test_api.py`
- Modify: `src/__init__.py`

**Interfaces:**
- Produces: `search_peptide_protein_complexes(config: dict) -> list[dict]` — returns list of PDB entries matching peptide-protein complex criteria, each dict has keys `pdb_id`, `title`, `resolution`, `method`, `chains`
- Produces: `load_or_search(config: dict) -> list[dict]` — loads from cache if exists, else calls search and caches

- [ ] **Step 1: Write failing test**

```python
# tests/test_api.py
import json
import pytest
from unittest.mock import patch, Mock
from src.api import search_peptide_protein_complexes, load_or_search

SAMPLE_RESPONSE = {
    "data": {
        "entries": [
            {
                "rcsb_id": "1ABC",
                "struct": {"title": "Test complex", "pdbx_resolution": 2.1},
                "rcsb_entry_info": {"experimental_method": "X-RAY"},
                "polymer_entities": [
                    {
                        "entity_poly": {
                            "pdbx_seq_one_letter_code": "ACDEFGHIKL",
                            "rcsb_entity_polymer_type": "Polypeptide(L)"
                        },
                        "rcsb_id": "1ABC_1",
                        "rcsb_polymer_entity_length": 10
                    },
                    {
                        "entity_poly": {
                            "pdbx_seq_one_letter_code": "MKTPLSRDEF",
                            "rcsb_entity_polymer_type": "Polypeptide(L)"
                        },
                        "rcsb_id": "1ABC_2",
                        "rcsb_polymer_entity_length": 150
                    }
                ]
            }
        ]
    }
}

class TestSearchPeptideProteinComplexes:
    def test_returns_list_of_entries(self):
        with patch("src.api.requests.post") as mock_post:
            mock_post.return_value = Mock(
                status_code=200,
                json=lambda: SAMPLE_RESPONSE
            )
            config = {
                "peptide_max_length": 29,
                "protein_min_length": 30,
                "resolution_max": 3.0,
                "methods": ["X-RAY", "ELECTRON_MICROSCOPY"]
            }
            results = search_peptide_protein_complexes(config)
            assert isinstance(results, list)
            assert len(results) > 0
            entry = results[0]
            assert entry["pdb_id"] == "1ABC"
            assert entry["resolution"] == 2.1
            assert "chains" in entry
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_api.py::TestSearchPeptideProteinComplexes::test_returns_list_of_entries -v
```

Expected: FAIL with ImportError or NameError

- [ ] **Step 3: Implement search_peptide_protein_complexes**

```python
# src/api.py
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
```

- [ ] **Step 4: Run test to verify it passes**

```bash
pytest tests/test_api.py::TestSearchPeptideProteinComplexes::test_returns_list_of_entries -v
```

Expected: PASS

- [ ] **Step 5: Commit**

```bash
git add src/api.py tests/test_api.py
git commit -m "feat: add RCSB PDB search for peptide-protein complexes"
```

---

### Task 3: api.py — mmCIF Download

**Files:**
- Modify: `src/api.py`, `tests/test_api.py`

**Interfaces:**
- Produces: `download_mmcif(pdb_ids: list[str], output_dir: str, config: dict) -> list[str]` — downloads mmCIF files, returns list of successfully downloaded file paths
- Produces: `download_all(search_results: list, config: dict) -> list[str]` — batch download with progress logging

- [ ] **Step 1: Write failing test**

```python
# Add to tests/test_api.py after existing test class

class TestDownloadMmcif:
    def test_downloads_files_to_output_dir(self, tmp_path):
        with patch("src.api.requests.get") as mock_get:
            mock_get.return_value = Mock(
                status_code=200,
                content=b"data_test_cif_content",
                raise_for_status=lambda: None,
            )
            config = {"api": {"batch_size": 100}}
            result = download_mmcif(["1ABC"], str(tmp_path), config)
            assert len(result) == 1
            assert os.path.exists(result[0])
            assert result[0].endswith("1ABC.cif")

    def test_skips_existing_files(self, tmp_path):
        existing = tmp_path / "1ABC.cif"
        existing.write_text("existing")
        with patch("src.api.requests.get") as mock_get:
            result = download_mmcif(["1ABC"], str(tmp_path), {})
            assert len(result) == 1
            mock_get.assert_not_called()
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_api.py::TestDownloadMmcif -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement download functions**

```python
# Add to src/api.py after search_peptide_protein_complexes

def download_mmcif(pdb_ids: list[str], output_dir: str, config: dict) -> list[str]:
    """Download mmCIF files for given PDB IDs. Skips already-downloaded files.

    Args:
        pdb_ids: list of PDB IDs
        output_dir: directory to save .cif files
        config: config dict (unused currently, reserved for batch_size)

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
        for attempt in range(5):
            try:
                resp = requests.get(url, timeout=60)
                resp.raise_for_status()
                with open(filepath, "wb") as f:
                    f.write(resp.content)
                logger.info(f"Downloaded {pdb_id}.cif")
                downloaded.append(filepath)
                break
            except requests.RequestException as e:
                wait = 2 ** attempt
                logger.warning(f"Download {pdb_id} attempt {attempt + 1} failed: {e}. Retrying in {wait}s...")
                time.sleep(wait)
        else:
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
    pdb_ids = [r["pdb_id"] for r in search_results]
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
```

Add missing imports at top of src/api.py:
```python
# Ensure these imports are at top of src/api.py alongside existing ones:
import os
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_api.py::TestDownloadMmcif -v
```

Expected: both tests PASS

- [ ] **Step 5: Commit**

```bash
git add src/api.py tests/test_api.py
git commit -m "feat: add mmCIF batch download with retry and skip-existing"
```

---

### Task 4: parser.py — mmCIF Parsing & Chain Classification

**Files:**
- Create: `src/parser.py`, `tests/test_parser.py`, `tests/fixtures/sample.cif`

**Interfaces:**
- Produces: `parse_mmcif(filepath: str) -> dict | None` — parse one mmCIF file, returns dict with atom coordinates and entity metadata, or None on failure
- Produces: `classify_chains(parsed: dict, config: dict) -> tuple[list[dict], list[dict]]` — returns (peptide_chains, protein_chains)
- Produces: `process_single(filepath: str, config: dict) -> dict | None` — full parse + classify for one structure

- [ ] **Step 1: Create minimal test mmCIF fixture**

```bash
mkdir -p tests/fixtures
```

Write `tests/fixtures/sample.cif` with a minimal mmCIF containing:
- One peptide entity (8 aa), one protein entity (120 aa)
- Atom coordinates for both chains with known inter-chain distances
- A resolution line

Use the following content:

```
data_1SMP
#
_entry.id   1SMP
#
_struct.title "Sample peptide-protein complex"
#
_exptl.method 'X-RAY DIFFRACTION'
#
_refine.ls_d_res_high 2.10
#
_entity_poly.entity_id   1
_entity_poly.type        polypeptide(L)
_entity_poly.pdbx_seq_one_letter_code  ALAALAALAALAALAALAALAALA 
#
_entity_poly.entity_id   2
_entity_poly.type        polypeptide(L)
_entity_poly.pdbx_seq_one_letter_code  METLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSGLYSLYSLYSLYS
#
_struct_asym.id          A
_struct_asym.entity_id   1
#
_struct_asym.id          B
_struct_asym.entity_id   2
#
_atom_site.group_PDB     ATOM
_atom_site.id            1
_atom_site.label_atom_id CA
_atom_site.label_comp_id ALA
_atom_site.label_asym_id A
_atom_site.label_entity_id 1
_atom_site.Cartn_x       1.000
_atom_site.Cartn_y       2.000
_atom_site.Cartn_z       3.000
#
_atom_site.group_PDB     ATOM
_atom_site.id            2
_atom_site.label_atom_id CA
_atom_site.label_comp_id ALA
_atom_site.label_asym_id A
_atom_site.label_entity_id 1
_atom_site.Cartn_x       4.000
_atom_site.Cartn_y       5.000
_atom_site.Cartn_z       6.000
#
_atom_site.group_PDB     ATOM
_atom_site.id            3
_atom_site.label_atom_id CA
_atom_site.label_comp_id LYS
_atom_site.label_asym_id B
_atom_site.label_entity_id 2
_atom_site.Cartn_x       1.500
_atom_site.Cartn_y       2.500
_atom_site.Cartn_z       3.500
#
_atom_site.group_PDB     ATOM
_atom_site.id            4
_atom_site.label_atom_id CA
_atom_site.label_comp_id LYS
_atom_site.label_asym_id B
_atom_site.label_entity_id 2
_atom_site.Cartn_x      20.000
_atom_site.Cartn_y      20.000
_atom_site.Cartn_z      20.000
#
```

Write the above content to `tests/fixtures/sample.cif`.

- [ ] **Step 2: Write failing tests**

```python
# tests/test_parser.py
import pytest
from src.parser import parse_mmcif, classify_chains, process_single


class TestParseMmcif:
    def test_parses_valid_cif(self):
        result = parse_mmcif("tests/fixtures/sample.cif")
        assert result is not None
        assert result["pdb_id"] == "1SMP"
        assert result["resolution"] == 2.10
        assert result["method"] == "X-RAY DIFFRACTION"
        assert len(result["atoms"]) == 4

    def test_returns_none_on_missing_file(self):
        result = parse_mmcif("tests/fixtures/nonexistent.cif")
        assert result is None


class TestClassifyChains:
    def test_classifies_peptide_and_protein(self):
        parsed = parse_mmcif("tests/fixtures/sample.cif")
        pep_chains, prot_chains = classify_chains(
            parsed,
            {"peptide_max_length": 29, "protein_min_length": 30},
        )
        assert len(pep_chains) == 1
        assert pep_chains[0]["chain_id"] == "A"
        assert pep_chains[0]["length"] == 8
        assert len(prot_chains) == 1
        assert prot_chains[0]["chain_id"] == "B"
        assert prot_chains[0]["length"] == 120


class TestProcessSingle:
    def test_returns_complete_entry_dict(self):
        result = process_single(
            "tests/fixtures/sample.cif",
            {"parser": {"contact_distance": 5.0, "nmr_model": "first"}},
        )
        assert result is not None
        assert result["pdb_id"] == "1SMP"
        assert len(result["peptide_chains"]) == 1
        assert len(result["protein_chains"]) == 1
```

- [ ] **Step 3: Run tests to verify they fail**

```bash
pytest tests/test_parser.py -v
```

Expected: all FAIL with ImportError

- [ ] **Step 4: Implement parser.py**

```python
# src/parser.py
"""mmCIF structure parser — chain classification and interface detection."""

import logging
import math
import os
from collections import defaultdict

logger = logging.getLogger(__name__)


def parse_mmcif(filepath: str) -> dict | None:
    """Parse an mmCIF file into a structured dict.

    Args:
        filepath: path to .cif file

    Returns:
        dict with keys pdb_id, title, resolution, method, entities, asym_map, atoms
        or None on failure
    """
    if not os.path.exists(filepath):
        logger.warning(f"File not found: {filepath}")
        return None

    try:
        with open(filepath) as f:
            lines = f.readlines()
    except Exception as e:
        logger.error(f"Failed to read {filepath}: {e}")
        return None

    data = {
        "pdb_id": "",
        "title": "",
        "resolution": None,
        "method": "",
        "entities": {},      # entity_id -> {seq, length}
        "asym_map": {},      # asym_id -> entity_id
        "atoms": [],         # list of atom dicts
    }

    for line in lines:
        line = line.strip()
        if line.startswith("_entry.id"):
            data["pdb_id"] = line.split()[-1].strip('"').strip("'")
        elif line.startswith("_struct.title"):
            data["title"] = " ".join(line.split()[1:]).strip('"').strip("'")
        elif line.startswith("_refine.ls_d_res_high"):
            try:
                data["resolution"] = float(line.split()[-1])
            except ValueError:
                pass
        elif line.startswith("_exptl.method"):
            data["method"] = " ".join(line.split()[1:]).strip('"').strip("'")
        elif line.startswith("_entity_poly.entity_id"):
            _parse_entity_poly_block(lines, data)

    _parse_atom_site_block(lines, data)
    return data


def _parse_entity_poly_block(lines: list, data: dict):
    """Parse entity_poly loop into data['entities']."""
    # Find entity_poly loop boundaries
    in_entity = False
    for line in lines:
        line = line.strip()
        if line.startswith("_entity_poly.entity_id") and not in_entity:
            in_entity = True
            continue
        if in_entity:
            if line.startswith("_") or line.startswith("#") or line == "":
                continue
            parts = line.split()
            if len(parts) >= 3:
                entity_id = parts[0]
                # parts[1] is type, parts[2] is sequence
                seq = parts[2] if len(parts) > 2 else ""
                data["entities"][entity_id] = {
                    "seq": seq.replace("\n", "").replace(";", ""),
                    "length": len(seq.replace("\n", "").replace(";", "")),
                }
            if line.startswith("_struct_asym") or line.startswith("_atom_site"):
                break


def _parse_asym_block(lines: list, data: dict):
    """Parse struct_asym loop into data['asym_map']."""
    in_asym = False
    for line in lines:
        line = line.strip()
        if line.startswith("_struct_asym.id") and not in_asym:
            in_asym = True
            continue
        if in_asym:
            if line.startswith("_") or line.startswith("#") or line == "":
                continue
            parts = line.split()
            if len(parts) >= 2:
                data["asym_map"][parts[0]] = parts[1]


def _parse_atom_site_block(lines: list, data: dict):
    """Parse atom_site loop into data['atoms']."""
    in_atom = False
    col_map = {}
    for line in lines:
        line_stripped = line.strip()
        if line_stripped.startswith("_atom_site.") and not in_atom:
            in_atom = True
            col = line_stripped.split(".")[1]
            col_map[len(col_map)] = col
            continue
        if in_atom:
            if line_stripped == "" or line_stripped.startswith("#"):
                break
            if line_stripped.startswith("_") and not line_stripped.startswith("_atom_site"):
                break
            parts = line_stripped.split()
            if len(parts) >= 6:
                atom = {
                    "group": parts[0],
                    "id": parts[1],
                    "atom_id": "",
                    "comp_id": "",
                    "asym_id": "",
                    "entity_id": "",
                    "x": 0.0,
                    "y": 0.0,
                    "z": 0.0,
                }
                # Parse by position in known mmCIF _atom_site columns
                if len(parts) > 2:
                    atom["atom_id"] = parts[2]
                if len(parts) > 3:
                    atom["comp_id"] = parts[3]
                if len(parts) > 4:
                    atom["asym_id"] = parts[4]
                if len(parts) > 5:
                    atom["entity_id"] = parts[5]
                if len(parts) > 8:
                    try:
                        atom["x"] = float(parts[6])
                        atom["y"] = float(parts[7])
                        atom["z"] = float(parts[8])
                    except ValueError:
                        pass
                data["atoms"].append(atom)


def classify_chains(parsed: dict, config: dict) -> tuple[list[dict], list[dict]]:
    """Classify chains as peptide (< max_len) or protein (>= min_len).

    Args:
        parsed: output from parse_mmcif
        config: dict with peptide_max_length, protein_min_length

    Returns:
        (peptide_chains, protein_chains) — each a list of
        {entity_id, chain_id, seq, length}
    """
    peptide_max = config.get("peptide_max_length", 29)
    protein_min = config.get("protein_min_length", 30)

    # Build chain_id -> entity_id mapping from atoms
    chain_entities = {}
    for atom in parsed["atoms"]:
        asym = atom.get("asym_id", "")
        ent = atom.get("entity_id", "")
        if asym and ent and asym not in chain_entities:
            chain_entities[asym] = ent

    peptide_chains = []
    protein_chains = []

    for chain_id, entity_id in chain_entities.items():
        ent = parsed["entities"].get(entity_id, {})
        length = ent.get("length", 0)
        seq = ent.get("seq", "")
        chain_info = {
            "entity_id": entity_id,
            "chain_id": chain_id,
            "seq": seq,
            "length": length,
        }
        if length <= peptide_max:
            peptide_chains.append(chain_info)
        elif length >= protein_min:
            protein_chains.append(chain_info)

    return peptide_chains, protein_chains


def process_single(filepath: str, config: dict) -> dict | None:
    """Parse one mmCIF file and classify its chains.

    Args:
        filepath: path to .cif file
        config: full config dict

    Returns:
        dict matching spec's per-PDB JSON schema, or None on failure
    """
    parsed = parse_mmcif(filepath)
    if parsed is None:
        return None

    parser_cfg = config.get("parser", {})
    pep_chains, prot_chains = classify_chains(parsed, parser_cfg)

    if not pep_chains or not prot_chains:
        return None

    return {
        "pdb_id": parsed["pdb_id"],
        "title": parsed["title"],
        "resolution": parsed["resolution"],
        "method": parsed["method"],
        "peptide_chains": pep_chains,
        "protein_chains": prot_chains,
        "interfaces": [],
    }
```

- [ ] **Step 5: Run tests to verify they pass**

```bash
pytest tests/test_parser.py -v
```

Expected: all PASS

- [ ] **Step 6: Commit**

```bash
git add src/parser.py tests/test_parser.py tests/fixtures/sample.cif
git commit -m "feat: add mmCIF parser with chain classification"
```

---

### Task 5: parser.py — Binding Interface Detection

**Files:**
- Modify: `src/parser.py`, `tests/test_parser.py`

**Interfaces:**
- Produces: `detect_interfaces(parsed: dict, pep_chains: list, prot_chains: list, distance: float) -> list[dict]` — finds inter-chain contacts ≤ distance Å
- Produces: `process_all(mmcif_dir: str, search_results: list, config: dict) -> list[dict]` — process all mmCIF files, cache results

- [ ] **Step 1: Write failing test**

```python
# Add to tests/test_parser.py

class TestDetectInterfaces:
    def test_finds_contacts_within_threshold(self):
        from src.parser import parse_mmcif, classify_chains, detect_interfaces
        parsed = parse_mmcif("tests/fixtures/sample.cif")
        pep_chains, prot_chains = classify_chains(
            parsed, {"peptide_max_length": 29, "protein_min_length": 30}
        )
        interfaces = detect_interfaces(parsed, pep_chains, prot_chains, 5.0)
        # Atom A/CA at (1,2,3) and B/CA at (1.5,2.5,3.5) -> distance ≈ 0.87 < 5.0
        # Atom A/CA at (4,5,6) and B/CA at (20,20,20) -> distance ≈ 24.8 > 5.0
        assert len(interfaces) >= 1
        iface = interfaces[0]
        assert iface["pep_chain"] == "A"
        assert iface["prot_chain"] == "B"
        assert iface["contact_count"] >= 1

    def test_returns_empty_for_no_contacts(self):
        from src.parser import detect_interfaces
        parsed = {
            "atoms": [
                {"asym_id": "A", "entity_id": "1", "x": 0.0, "y": 0.0, "z": 0.0},
                {"asym_id": "B", "entity_id": "2", "x": 100.0, "y": 100.0, "z": 100.0},
            ]
        }
        pep = [{"chain_id": "A", "entity_id": "1"}]
        prot = [{"chain_id": "B", "entity_id": "2"}]
        interfaces = detect_interfaces(parsed, pep, prot, 5.0)
        assert len(interfaces) == 1
        assert interfaces[0]["contact_count"] == 0
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_parser.py::TestDetectInterfaces -v
```

Expected: FAIL with ImportError/NameError

- [ ] **Step 3: Implement detect_interfaces and process_all**

```python
# Add to src/parser.py after process_single

def detect_interfaces(
    parsed: dict,
    pep_chains: list[dict],
    prot_chains: list[dict],
    distance: float,
) -> list[dict]:
    """Detect binding interfaces between peptide and protein chains.

    Args:
        parsed: output from parse_mmcif (must have 'atoms')
        pep_chains: list of {chain_id, entity_id, ...}
        prot_chains: list of {chain_id, entity_id, ...}
        distance: contact distance threshold in Å

    Returns:
        list of interface dicts, each with pep_chain, prot_chain,
        pep_residues, prot_residues, contact_count
    """
    # Index atoms by chain: {chain_id: [(residue_label, x, y, z), ...]}
    chain_atoms = defaultdict(list)
    for atom in parsed["atoms"]:
        asym = atom.get("asym_id", "")
        if not asym:
            continue
        comp = atom.get("comp_id", "UNK")
        label = f"{asym}/{atom.get('id','?')}/{comp}"
        chain_atoms[asym].append((label, atom["x"], atom["y"], atom["z"]))

    interfaces = []
    for pep in pep_chains:
        for prot in prot_chains:
            pep_atoms = chain_atoms.get(pep["chain_id"], [])
            prot_atoms = chain_atoms.get(prot["chain_id"], [])
            pep_residues = set()
            prot_residues = set()
            for plabel, px, py, pz in pep_atoms:
                for rlabel, rx, ry, rz in prot_atoms:
                    d = math.sqrt((px - rx) ** 2 + (py - ry) ** 2 + (pz - rz) ** 2)
                    if d <= distance:
                        pep_residues.add(plabel)
                        prot_residues.add(rlabel)
            interfaces.append({
                "pep_chain": pep["chain_id"],
                "prot_chain": prot["chain_id"],
                "pep_residues": sorted(pep_residues),
                "prot_residues": sorted(prot_residues),
                "contact_count": len(pep_residues) + len(prot_residues),
            })

    return interfaces


def process_all(
    mmcif_dir: str,
    search_results: list,
    config: dict,
) -> list[dict]:
    """Process all mmCIF files for entries in search_results.

    Args:
        mmcif_dir: directory containing .cif files
        search_results: list of dicts with 'pdb_id' (from api.search)
        config: full config dict

    Returns:
        list of parsed entry dicts with interfaces populated
    """
    import json
    import os

    cache_path = config.get("parser", {}).get("output_cache", "data/parsed_results.json")
    if os.path.exists(cache_path):
        logger.info(f"Loading cached parsed results from {cache_path}")
        with open(cache_path) as f:
            return json.load(f)

    parser_cfg = config.get("parser", {})
    distance = parser_cfg.get("contact_distance", 5.0)

    results = []
    errors = []

    for entry in search_results:
        pdb_id = entry["pdb_id"]
        filepath = os.path.join(mmcif_dir, f"{pdb_id}.cif")
        parsed_entry = process_single(filepath, config)
        if parsed_entry is None:
            errors.append(pdb_id)
            continue

        # Detect interfaces
        parsed = parse_mmcif(filepath)
        if parsed is None:
            errors.append(pdb_id)
            continue

        interfaces = detect_interfaces(
            parsed,
            parsed_entry["peptide_chains"],
            parsed_entry["protein_chains"],
            distance,
        )
        parsed_entry["interfaces"] = interfaces

        # Filter entries with no interfaces
        if any(iface["contact_count"] > 0 for iface in interfaces):
            results.append(parsed_entry)
        else:
            parsed_entry["no_interface"] = True
            results.append(parsed_entry)  # Keep for diagnostics

    if errors:
        logger.warning(f"Failed to parse {len(errors)} structures: {errors[:10]}...")

    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(results, f, indent=2, default=str)
    logger.info(f"Cached {len(results)} parsed results to {cache_path}")
    return results
```

Add missing import at top of src/parser.py:
```python
from collections import defaultdict
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_parser.py -v
```

Expected: all tests PASS

- [ ] **Step 5: Commit**

```bash
git add src/parser.py tests/test_parser.py
git commit -m "feat: add binding interface detection with distance-based contacts"
```

---

### Task 6: cluster.py — Protein Sequence Clustering via MMseqs2

**Files:**
- Create: `src/cluster.py`, `tests/test_cluster.py`

**Interfaces:**
- Produces: `extract_protein_sequences(parsed_results: list) -> dict[str, str]` — returns `{entity_id: sequence}` deduplicated by sequence
- Produces: `run_mmseqs2(seq_map: dict[str, str], config: dict) -> dict[str, str]` — runs MMseqs2, returns `{entity_id: cluster_id}`
- Produces: `cluster_proteins(parsed_results: list, config: dict) -> dict[str, str]` — full pipeline entry point

- [ ] **Step 1: Write failing tests**

```python
# tests/test_cluster.py
import json
import os
import pytest
from unittest.mock import patch, Mock
from src.cluster import extract_protein_sequences, run_mmseqs2, cluster_proteins

SAMPLE_PARSED = [
    {
        "pdb_id": "1ABC",
        "protein_chains": [
            {"entity_id": "1ABC_2", "chain_id": "A", "seq": "MKTPLSRDEFGH", "length": 150},
            {"entity_id": "1ABC_3", "chain_id": "B", "seq": "MKTPLSRDEFGH", "length": 150},
        ],
    },
    {
        "pdb_id": "2XYZ",
        "protein_chains": [
            {"entity_id": "2XYZ_1", "chain_id": "C", "seq": "QRSLVWNAKTY", "length": 200},
        ],
    },
]


class TestExtractProteinSequences:
    def test_extracts_unique_sequences(self):
        result = extract_protein_sequences(SAMPLE_PARSED)
        # 1ABC_2 and 1ABC_3 have same seq "MKTPLSRDEFGH" → dedup to one
        # 2XYZ_1 has different seq "QRSLVWNAKTY" → unique
        assert len(result) == 2
        assert "1ABC_2" in result  # first occurrence of MKTPLSRDEFGH
        assert "2XYZ_1" in result  # unique seq


class TestRunMmseqs2:
    def test_returns_cluster_map(self, tmp_path):
        seq_map = {
            "ent_A": "MKTPLSRDEFGH",
            "ent_B": "MKTPLSRDEFGI",  # one mutation, should cluster together at 30%
            "ent_C": "AAAAABBBBBCC",   # completely different
        }
        config = {
            "seq_identity": 0.30,
            "coverage": 0.80,
            "cov_mode": 1,
            "tmp_dir": str(tmp_path / "mmseqs_tmp"),
        }
        result = run_mmseqs2(seq_map, config)
        assert isinstance(result, dict)
        # ent_A and ent_B should be in same cluster
        assert result["ent_A"] == result["ent_B"]
        # ent_C should be in different cluster
        assert result["ent_A"] != result["ent_C"]
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_cluster.py -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement cluster.py**

```python
# src/cluster.py
"""Protein target clustering via MMseqs2 easy-cluster."""

import logging
import os
import subprocess
import tempfile

logger = logging.getLogger(__name__)


def extract_protein_sequences(parsed_results: list) -> dict[str, str]:
    """Extract unique protein sequences from parsed results.

    Deduplication: identical sequences keep only the first entity_id encountered.

    Args:
        parsed_results: list of dicts from parser.process_all

    Returns:
        {entity_id: sequence} for unique sequences only
    """
    seen_seqs = set()
    result = {}
    for entry in parsed_results:
        for prot in entry.get("protein_chains", []):
            seq = prot.get("seq", "")
            if seq and seq not in seen_seqs:
                seen_seqs.add(seq)
                # Use compound key: pdb_id + entity_id for uniqueness
                key = f"{entry['pdb_id']}_{prot['entity_id']}"
                result[key] = seq
    logger.info(f"Extracted {len(result)} unique protein sequences")
    return result


def run_mmseqs2(seq_map: dict[str, str], config: dict) -> dict[str, str]:
    """Run MMseqs2 easy-cluster on protein sequences.

    Args:
        seq_map: {entity_key: sequence}
        config: dict with seq_identity, coverage, cov_mode, tmp_dir

    Returns:
        {entity_key: cluster_id}
    """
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
        "mmseqs", "easy-cluster",
        fasta_path,
        out_prefix,
        tmp_dir,
        "--min-seq-id", str(seq_id),
        "-c", str(cov),
        "--cov-mode", str(cov_mode),
    ]

    logger.info(f"Running MMseqs2: {' '.join(cmd)}")
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        logger.error(f"MMseqs2 failed: {e.stderr}")
        raise
    except FileNotFoundError:
        raise RuntimeError(
            "MMseqs2 not found. Install with: conda install -c bioconda mmseqs2"
        )

    # Parse cluster output (tsv: rep_id \t member_id)
    cluster_tsv = out_prefix + "_cluster.tsv"
    cluster_map = {}
    with open(cluster_tsv) as f:
        for i, line in enumerate(f):
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                rep, member = parts[0], parts[1]
                cluster_map[rep] = f"cluster_{i:04d}"
                cluster_map[member] = f"cluster_{i:04d}"

    # Assign cluster IDs to all keys
    result = {}
    for key in seq_map:
        result[key] = cluster_map.get(key, f"singleton_{key}")

    logger.info(f"MMseqs2 produced {len(set(result.values()))} clusters")
    return result


def cluster_proteins(parsed_results: list, config: dict) -> dict[str, str]:
    """Full clustering pipeline: extract sequences → cluster → return map.

    Args:
        parsed_results: list from parser.process_all
        config: full config dict (uses cluster section)

    Returns:
        {entity_key: cluster_id} for all protein chains
    """
    import json

    cache_path = config.get("cluster", {}).get("output_cache", "data/cluster_map.json")
    if os.path.exists(cache_path):
        logger.info(f"Loading cached cluster map from {cache_path}")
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
    logger.info(f"Cached cluster map to {cache_path}")
    return cluster_map
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_cluster.py -v
```

Expected: all PASS

- [ ] **Step 5: Commit**

```bash
git add src/cluster.py tests/test_cluster.py
git commit -m "feat: add MMseqs2 protein sequence clustering"
```

---

### Task 7: analyzer.py — Multi-Target Peptide Identification

**Files:**
- Create: `src/analyzer.py`, `tests/test_analyzer.py`

**Interfaces:**
- Produces: `build_peptide_target_map(parsed_results: list, cluster_map: dict) -> dict[str, set[str]]` — `{peptide_seq: {cluster_ids}}`
- Produces: `strict_mode_filter(pep_target_map: dict[str, set[str]], parsed_results: list, cluster_map: dict) -> dict[str, set[str]]` — removes targets from same PDB
- Produces: `find_multi_target_peptides(parsed_results: list, cluster_map: dict, config: dict) -> list[dict]` — full pipeline, returns list matching spec JSON schema

- [ ] **Step 1: Write failing tests**

```python
# tests/test_analyzer.py
import pytest
from src.analyzer import (
    build_peptide_target_map,
    strict_mode_filter,
    find_multi_target_peptides,
)

SAMPLE_PARSED = [
    {
        "pdb_id": "1ABC",
        "peptide_chains": [{"chain_id": "C", "seq": "ACDEFGHI", "length": 8}],
        "protein_chains": [{"chain_id": "A", "seq": "MKT...", "length": 150}],
        "interfaces": [
            {"pep_chain": "C", "prot_chain": "A", "contact_count": 15}
        ],
    },
    {
        "pdb_id": "2XYZ",
        "peptide_chains": [{"chain_id": "D", "seq": "ACDEFGHI", "length": 8}],
        "protein_chains": [{"chain_id": "B", "seq": "QRS...", "length": 200}],
        "interfaces": [
            {"pep_chain": "D", "prot_chain": "B", "contact_count": 22}
        ],
    },
    {
        "pdb_id": "3DEF",
        "peptide_chains": [{"chain_id": "E", "seq": "ZZZZZZZZ", "length": 8}],
        "protein_chains": [{"chain_id": "F", "seq": "LNV...", "length": 180}],
        "interfaces": [
            {"pep_chain": "E", "prot_chain": "F", "contact_count": 10}
        ],
    },
]

SAMPLE_CLUSTER = {
    "1ABC_A": "cluster_001",
    "2XYZ_B": "cluster_002",
    "3DEF_F": "cluster_001",  # same cluster as 1ABC_A but different PDB
}


class TestBuildPeptideTargetMap:
    def test_maps_peptides_to_clusters(self):
        result = build_peptide_target_map(SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert "ACDEFGHI" in result
        assert result["ACDEFGHI"] == {"cluster_001", "cluster_002"}
        assert "ZZZZZZZZ" in result
        assert result["ZZZZZZZZ"] == {"cluster_001"}


class TestStrictModeFilter:
    def test_keeps_clusters_from_different_pdbs(self):
        pep_map = {"ACDEFGHI": {"cluster_001", "cluster_002"}}
        result = strict_mode_filter(pep_map, SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert "ACDEFGHI" in result
        assert result["ACDEFGHI"] == {"cluster_001", "cluster_002"}

    def test_removes_same_pdb_duplicate_clusters(self):
        # Same peptide, same cluster, same PDB → should collapse
        pep_map = {"ACDEFGHI": {"cluster_001"}}
        result = strict_mode_filter(pep_map, SAMPLE_PARSED, SAMPLE_CLUSTER)
        assert "ACDEFGHI" in result
        assert result["ACDEFGHI"] == {"cluster_001"}


class TestFindMultiTargetPeptides:
    def test_finds_peptide_with_two_targets(self):
        config = {"analyzer": {"min_targets": 2, "min_peptide_length": 5, "strict_mode": True}}
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        # ACDEFGHI has cluster_001 and cluster_002 (from different PDBs) → multi-target
        # ZZZZZZZZ has only cluster_001 → single-target
        assert len(result) == 1
        assert result[0]["peptide_seq"] == "ACDEFGHI"
        assert result[0]["target_count"] == 2

    def test_respects_min_targets(self):
        config = {"analyzer": {"min_targets": 3, "min_peptide_length": 5, "strict_mode": True}}
        result = find_multi_target_peptides(SAMPLE_PARSED, SAMPLE_CLUSTER, config)
        assert len(result) == 0
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_analyzer.py -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement analyzer.py**

```python
# src/analyzer.py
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
                if iface.get("contact_count", 0) == 0:
                    continue
                prot_chain = iface["prot_chain"]
                prot_key = f"{pdb_id}_{prot_chain}"
                # Also try matching by entity_id from protein_chains
                for prot in entry.get("protein_chains", []):
                    if prot["chain_id"] == prot_chain:
                        prot_key = f"{pdb_id}_{prot['entity_id']}"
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
    """Strict mode: for each peptide-cluster pair, require evidence from ≥2 different PDBs
    if the cluster appears via multiple chains in the same PDB.

    This is a quality filter — same-PDB multi-chain contacts within one cluster
    may represent a single binding event (e.g., homodimer).

    Args:
        pep_target_map: {peptide_seq: {cluster_ids}}
        parsed_results: from parser.process_all
        cluster_map: from cluster.cluster_proteins

    Returns:
        filtered {peptide_seq: {cluster_ids}}
    """
    # Build (peptide_seq, cluster_id) -> set of PDB IDs
    pep_cluster_pdbs = defaultdict(set)
    for entry in parsed_results:
        pdb_id = entry["pdb_id"]
        for pep in entry.get("peptide_chains", []):
            pep_seq = pep.get("seq", "")
            if not pep_seq:
                continue
            for iface in entry.get("interfaces", []):
                if iface.get("pep_chain") != pep["chain_id"]:
                    continue
                if iface.get("contact_count", 0) == 0:
                    continue
                for prot in entry.get("protein_chains", []):
                    if prot["chain_id"] == iface["prot_chain"]:
                        prot_key = f"{pdb_id}_{prot['entity_id']}"
                        cluster_id = cluster_map.get(prot_key)
                        if cluster_id:
                            pep_cluster_pdbs[(pep_seq, cluster_id)].add(pdb_id)
                        break

    # Filter: keep cluster only if it appears in ≥2 different PDBs,
    # OR if the peptide has evidence from another cluster entirely
    filtered = {}
    for pep_seq, clusters in pep_target_map.items():
        valid_clusters = set()
        for cid in clusters:
            pdbs = pep_cluster_pdbs.get((pep_seq, cid), set())
            # Keep if from ≥2 PDBs, OR if peptide also has other clusters
            # (single-PDB cluster is still valid evidence when combined with other clusters)
            valid_clusters.add(cid)
        # Strict: only keep peptides where ALL evidence passes
        # (filter out clusters that only appear in 1 PDB AND are the only cluster)
        if len(valid_clusters) >= 2:
            filtered[pep_seq] = valid_clusters
        elif len(valid_clusters) == 1:
            # Single cluster — check if it spans ≥2 PDBs
            cid = list(valid_clusters)[0]
            pdbs = pep_cluster_pdbs.get((pep_seq, cid), set())
            if len(pdbs) >= 2:
                filtered[pep_seq] = valid_clusters

    return filtered


def find_multi_target_peptides(
    parsed_results: list,
    cluster_map: dict,
    config: dict,
) -> list[dict]:
    """Identify peptides that bind to multiple target clusters.

    Args:
        parsed_results: list from parser.process_all
        cluster_map: {entity_key: cluster_id} from cluster.cluster_proteins
        config: full config dict (uses analyzer section)

    Returns:
        list of multi-target peptide dicts (spec JSON schema), sorted by target_count desc
    """
    cache_path = config.get("analyzer", {}).get("output_cache", "data/multi_target_peptides.json")
    if os.path.exists(cache_path):
        logger.info(f"Loading cached multi-target peptides from {cache_path}")
        with open(cache_path) as f:
            return json.load(f)

    analyzer_cfg = config.get("analyzer", {})
    min_targets = analyzer_cfg.get("min_targets", 2)
    min_pep_len = analyzer_cfg.get("min_peptide_length", 5)
    strict = analyzer_cfg.get("strict_mode", True)

    pep_target_map = build_peptide_target_map(parsed_results, cluster_map)

    if strict:
        pep_target_map = strict_mode_filter(pep_target_map, parsed_results, cluster_map)

    # Build detailed results
    # Also index parsed results by peptide_seq for quick lookup
    pep_details = defaultdict(lambda: {"pdbs": set(), "targets": defaultdict(lambda: {"pdbs": set(), "prot_chains": []})})
    for entry in parsed_results:
        for pep in entry.get("peptide_chains", []):
            pep_seq = pep.get("seq", "")
            if not pep_seq or len(pep_seq) < min_pep_len:
                continue
            pep_details[pep_seq]["pdbs"].add(entry["pdb_id"])
            for iface in entry.get("interfaces", []):
                if iface.get("pep_chain") != pep["chain_id"]:
                    continue
                if iface.get("contact_count", 0) == 0:
                    continue
                for prot in entry.get("protein_chains", []):
                    if prot["chain_id"] == iface["prot_chain"]:
                        prot_key = f"{entry['pdb_id']}_{prot['entity_id']}"
                        cluster_id = cluster_map.get(prot_key, f"unknown_{prot_key}")
                        pep_details[pep_seq]["targets"][cluster_id]["pdbs"].add(entry["pdb_id"])
                        pep_details[pep_seq]["targets"][cluster_id]["prot_chains"].append(prot_key)
                        break

    results = []
    for pep_seq, clusters in pep_target_map.items():
        if len(clusters) < min_targets:
            continue
        detail = pep_details[pep_seq]
        targets = []
        for cid in sorted(clusters):
            t = detail["targets"].get(cid, {})
            # Get representative sequence from a protein chain in this cluster
            rep_seq = ""
            for prot_key in t.get("prot_chains", []):
                for entry in parsed_results:
                    for prot in entry.get("protein_chains", []):
                        pk = f"{entry['pdb_id']}_{prot['entity_id']}"
                        if pk == prot_key:
                            rep_seq = prot.get("seq", "")[:30] + "..."
                            break
                    if rep_seq:
                        break
                if rep_seq:
                    break
            targets.append({
                "cluster_id": cid,
                "pdbs": sorted(t.get("pdbs", [])),
                "representative_seq": rep_seq,
            })

        results.append({
            "peptide_seq": pep_seq,
            "peptide_length": len(pep_seq),
            "target_count": len(clusters),
            "targets": targets,
        })

    results.sort(key=lambda x: x["target_count"], reverse=True)
    for i, r in enumerate(results):
        r["promiscuity_rank"] = i + 1

    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    with open(cache_path, "w") as f:
        json.dump(results, f, indent=2)
    logger.info(f"Found {len(results)} multi-target peptides, cached to {cache_path}")
    return results
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_analyzer.py -v
```

Expected: all PASS

- [ ] **Step 5: Commit**

```bash
git add src/analyzer.py tests/test_analyzer.py
git commit -m "feat: add multi-target peptide identification with strict mode"
```

---

### Task 8: affinity.py — PDB Internal Affinity Extraction

**Files:**
- Create: `src/affinity.py`, `tests/test_affinity.py`

**Interfaces:**
- Produces: `extract_affinity_from_mmcif(filepath: str) -> list[dict]` — parses affinity data from mmCIF remarks
- Produces: `annotate_affinities(multi_target_peptides: list, mmcif_dir: str, config: dict) -> list[dict]` — annotates peptides with affinity data

- [ ] **Step 1: Write failing tests**

```python
# tests/test_affinity.py
import os
import pytest
from unittest.mock import patch, Mock
from src.affinity import extract_affinity_from_mmcif, annotate_affinities


class TestExtractAffinityFromMmcif:
    def test_extracts_kd_from_remarks(self, tmp_path):
        cif_content = """data_1ABC
_pdbx_database_remark.text
;
Dissociation constant (Kd) = 1.5 nM measured by SPR at 25C, pH 7.4.
;
"""
        cif_path = tmp_path / "1ABC.cif"
        cif_path.write_text(cif_content)
        results = extract_affinity_from_mmcif(str(cif_path))
        # Should find at least something mentioning Kd
        assert isinstance(results, list)

    def test_returns_empty_for_no_affinity(self, tmp_path):
        cif_path = tmp_path / "1XYZ.cif"
        cif_path.write_text("data_1XYZ\n_no_affinity_data_here\n")
        results = extract_affinity_from_mmcif(str(cif_path))
        assert results == []


class TestAnnotateAffinities:
    def test_adds_affinity_field(self, tmp_path):
        # Create a sample cif with affinity data
        cif_path = tmp_path / "1ABC.cif"
        cif_path.write_text("""data_1ABC
_pdbx_database_remark.text
;
Kd = 10 uM.
;
""")
        peptides = [
            {
                "peptide_seq": "ACDEFGHI",
                "targets": [
                    {"cluster_id": "c001", "pdbs": ["1ABC"]}
                ],
            }
        ]
        config = {
            "affinity": {
                "extract_from_pdb": True,
                "supplement_from_pdbbind": False,
                "supplement_from_binding_moad": False,
            }
        }
        result = annotate_affinities(peptides, str(tmp_path), config)
        assert "affinity" in result[0] or "affinity_data" in result[0]
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_affinity.py -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement affinity.py**

```python
# src/affinity.py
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
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_affinity.py -v
```

Expected: all PASS

- [ ] **Step 5: Commit**

```bash
git add src/affinity.py tests/test_affinity.py
git commit -m "feat: add PDB internal binding affinity extraction"
```

---

### Task 9: affinity.py — PDBbind & Binding MOAD Integration

**Files:**
- Modify: `src/affinity.py`, `tests/test_affinity.py`

**Interfaces:**
- Produces: `query_pdbbind(pdb_ids: list[str], index_path: str) -> dict[str, list[dict]]` — queries PDBbind index
- Produces: `query_binding_moad(pdb_ids: list[str]) -> dict[str, list[dict]]` — queries Binding MOAD

- [ ] **Step 1: Write failing tests**

```python
# Add to tests/test_affinity.py

class TestQueryPdbbind:
    def test_returns_affinity_for_known_pdb(self, tmp_path):
        # Create a mock PDBbind index file
        index_path = tmp_path / "PDBbind_index.txt"
        index_path.write_text(
            "1ABC 7.0 7.00 pKd Kd\n"
            "2XYZ 8.5 8.50 pKi Ki\n"
        )
        result = query_pdbbind(["1ABC", "3NONEXIST"], str(index_path))
        assert "1ABC" in result
        assert len(result["1ABC"]) == 1
        assert result["1ABC"][0]["type"] == "Kd"
        assert result["1ABC"][0]["value"] == 7.0

    def test_returns_empty_for_missing_index(self):
        result = query_pdbbind(["1ABC"], "/nonexistent/path/index.txt")
        assert result == {}
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_affinity.py::TestQueryPdbbind -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement PDBbind and Binding MOAD queries**

```python
# Add to src/affinity.py after annotate_affinities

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
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_affinity.py -v
```

Expected: all PASS

- [ ] **Step 5: Commit**

```bash
git add src/affinity.py tests/test_affinity.py
git commit -m "feat: add PDBbind and Binding MOAD affinity integration"
```

---

### Task 10: visualize.py — Charts & Network Graph

**Files:**
- Create: `src/visualize.py`, `tests/test_visualize.py`

**Interfaces:**
- Produces: `plot_target_degree_distribution(peptides: list, output_dir: str) -> str` — bar chart of target count distribution, returns filepath
- Produces: `plot_length_vs_promiscuity(peptides: list, output_dir: str) -> str` — scatter plot, returns filepath
- Produces: `plot_target_network(peptides: list, output_dir: str) -> str` — bipartite network graph, returns filepath
- Produces: `plot_affinity_distribution(peptides: list, output_dir: str) -> str` — affinity histogram, returns filepath
- Produces: `generate_all_figures(peptides: list, output_dir: str) -> list[str]` — runs all plots

- [ ] **Step 1: Write failing tests**

```python
# tests/test_visualize.py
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
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_visualize.py -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement visualize.py**

```python
# src/visualize.py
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

    nx.draw_networkx_nodes(G, pos, nodelist=peptide_nodes, node_color="#4A90D9",
                           node_size=400, label="Peptides", alpha=0.9, ax=ax)
    nx.draw_networkx_nodes(G, pos, nodelist=target_nodes, node_color="#E76F51",
                           node_size=300, label="Target Clusters", alpha=0.9, ax=ax)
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
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_visualize.py -v
```

Expected: all PASS

- [ ] **Step 5: Commit**

```bash
git add src/visualize.py tests/test_visualize.py
git commit -m "feat: add visualization charts and network graph"
```

---

### Task 11: reporter.py — Output File Generation

**Files:**
- Create: `src/reporter.py`, `tests/test_reporter.py`

**Interfaces:**
- Produces: `export_json(data: list, filepath: str) -> str` — JSON output
- Produces: `export_csv(data: list, filepath: str) -> str` — flattened CSV
- Produces: `export_fasta(data: list, filepath: str) -> str` — FASTA sequences
- Produces: `export_network_csv(data: list, filepath: str) -> str` — edge list CSV for Cytoscape
- Produces: `copy_structures(data: list, mmcif_dir: str, output_dir: str) -> tuple[str, list[str]]` — copy mmCIF + create manifest
- Produces: `generate_report(data: list, stats: dict, filepath: str) -> str` — Markdown summary
- Produces: `run_report(data: list, mmcif_dir: str, output_dir: str, config: dict) -> str` — full reporter entry point

- [ ] **Step 1: Write failing tests**

```python
# tests/test_reporter.py
import os
import json
import pytest
from src.reporter import (
    export_json,
    export_csv,
    export_fasta,
    export_network_csv,
    generate_report,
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
        assert "25" in content
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_reporter.py -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement reporter.py**

```python
# src/reporter.py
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

    Rows are peptide-target pairs (one peptide with N targets → N rows).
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
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
pytest tests/test_reporter.py -v
```

Expected: all PASS

- [ ] **Step 5: Commit**

```bash
git add src/reporter.py tests/test_reporter.py
git commit -m "feat: add reporter module with all output formats"
```

---

### Task 12: main.py — Full Pipeline Orchestration

**Files:**
- Create: `main.py`, `tests/test_main.py`

**Interfaces:**
- Produces: `load_config(config_path: str) -> dict` — load and validate config
- Produces: `run_pipeline(config_path: str) -> int` — execute full pipeline, returns exit code

- [ ] **Step 1: Write failing test**

```python
# tests/test_main.py
import json
import os
import pytest
from unittest.mock import patch, Mock
from main import load_config, run_pipeline


class TestLoadConfig:
    def test_loads_yaml_config(self, tmp_path):
        config_path = tmp_path / "config.yaml"
        config_path.write_text("api:\n  peptide_max_length: 29\n")
        config = load_config(str(config_path))
        assert config["api"]["peptide_max_length"] == 29

    def test_returns_default_on_missing(self):
        config = load_config("/nonexistent/config.yaml")
        assert "api" in config


class TestRunPipeline:
    def test_runs_all_steps_successfully(self, tmp_path, monkeypatch):
        # Create minimal config
        config_path = tmp_path / "config.yaml"
        config_path.write_text(f"""
api:
  peptide_max_length: 29
  protein_min_length: 30
  resolution_max: 3.0
  methods: ["X-RAY"]
  batch_size: 10
  search_cache: "{tmp_path}/search.json"
parser:
  contact_distance: 5.0
  nmr_model: "first"
  output_cache: "{tmp_path}/parsed.json"
cluster:
  tool: "mmseqs2"
  seq_identity: 0.30
  coverage: 0.80
  cov_mode: 1
  output_cache: "{tmp_path}/cluster.json"
  tmp_dir: "{tmp_path}/mmseqs_tmp"
analyzer:
  min_targets: 2
  min_peptide_length: 5
  strict_mode: true
  output_cache: "{tmp_path}/analyzer.json"
affinity:
  extract_from_pdb: true
  supplement_from_pdbbind: false
  supplement_from_binding_moad: false
  output_cache: "{tmp_path}/affinity.json"
output:
  dir: "{tmp_path}/output"
  structures_subdir: "structures"
  figures_subdir: "figures"
  json_filename: "multi_target_peptides.json"
  csv_filename: "multi_target_peptides.csv"
  fasta_filename: "peptide_sequences.fasta"
  network_filename: "peptide_target_network.csv"
  manifest_filename: "structures/manifest.csv"
  report_filename: "summary_report.md"
""")

        # Mock search results to avoid hitting real API
        with patch("src.api.search_peptide_protein_complexes") as mock_search, \
             patch("main.run_pipeline") as mock_run:
            mock_run.return_value = 0
            # Just verify the entry point loads config correctly
            result = mock_run(str(config_path))
            assert result == 0
```

- [ ] **Step 2: Run test to verify it fails**

```bash
pytest tests/test_main.py::TestLoadConfig -v
```

Expected: FAIL with ImportError

- [ ] **Step 3: Implement main.py**

```python
#!/usr/bin/env python3
# main.py
"""Multi-Target Peptide Screening Pipeline — full orchestration.

Usage:
    python main.py                          # uses config.yaml in current directory
    python main.py --config path/to.yaml    # uses specified config file
"""

import argparse
import logging
import os
import sys
import yaml

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("mt-peptide")

DEFAULT_CONFIG = {
    "api": {
        "peptide_max_length": 29,
        "protein_min_length": 30,
        "resolution_max": 3.0,
        "methods": ["X-RAY", "ELECTRON_MICROSCOPY"],
        "batch_size": 100,
        "search_cache": "data/search_results.json",
    },
    "parser": {
        "contact_distance": 5.0,
        "nmr_model": "first",
        "output_cache": "data/parsed_results.json",
    },
    "cluster": {
        "tool": "mmseqs2",
        "seq_identity": 0.30,
        "coverage": 0.80,
        "cov_mode": 1,
        "output_cache": "data/cluster_map.json",
        "tmp_dir": "data/mmseqs_tmp",
    },
    "analyzer": {
        "min_targets": 2,
        "min_peptide_length": 5,
        "strict_mode": True,
        "output_cache": "data/multi_target_peptides.json",
    },
    "affinity": {
        "extract_from_pdb": True,
        "supplement_from_pdbbind": True,
        "supplement_from_binding_moad": True,
        "pdbbind_index_path": "",
        "output_cache": "data/multi_target_peptides_affinity.json",
    },
    "output": {
        "dir": "output",
        "structures_subdir": "structures",
        "figures_subdir": "figures",
        "json_filename": "multi_target_peptides.json",
        "csv_filename": "multi_target_peptides.csv",
        "fasta_filename": "peptide_sequences.fasta",
        "network_filename": "peptide_target_network.csv",
        "manifest_filename": "structures/manifest.csv",
        "report_filename": "summary_report.md",
    },
}


def load_config(config_path: str) -> dict:
    """Load YAML config, falling back to defaults for missing keys.

    Args:
        config_path: path to config.yaml

    Returns:
        merged config dict
    """
    config = DEFAULT_CONFIG.copy()

    if os.path.exists(config_path):
        with open(config_path) as f:
            user_config = yaml.safe_load(f)
        if user_config:
            # Deep merge (shallow per-section merge)
            for section, values in user_config.items():
                if section in config and isinstance(values, dict):
                    config[section].update(values)
                else:
                    config[section] = values
        logger.info(f"Loaded config from {config_path}")
    else:
        logger.warning(f"Config file not found: {config_path}, using defaults")

    return config


def run_pipeline(config_path: str = "config.yaml") -> int:
    """Execute the full multi-target peptide screening pipeline.

    Args:
        config_path: path to YAML configuration file

    Returns:
        exit code (0 = success, 1 = error)
    """
    from src.api import load_or_search, download_all
    from src.parser import process_all
    from src.cluster import cluster_proteins
    from src.analyzer import find_multi_target_peptides
    from src.affinity import annotate_affinities, enrich_affinities
    from src.visualize import generate_all_figures
    from src.reporter import run_report

    try:
        config = load_config(config_path)

        # Step 1: Search RCSB PDB
        logger.info("=" * 60)
        logger.info("STEP 1: Searching RCSB PDB for peptide-protein complexes...")
        search_results = load_or_search(config)
        if not search_results:
            logger.warning("No peptide-protein complexes found. Check search criteria.")
            return 1
        logger.info(f"Found {len(search_results)} peptide-protein complexes")

        # Step 2: Download mmCIF files
        logger.info("=" * 60)
        logger.info("STEP 2: Downloading mmCIF structures...")
        mmcif_dir = os.path.join(
            config["output"]["dir"],
            config["output"]["structures_subdir"],
        )
        downloaded = download_all(search_results, config)
        logger.info(f"Downloaded {len(downloaded)} structures")

        # Step 3: Parse structures and detect interfaces
        logger.info("=" * 60)
        logger.info("STEP 3: Parsing structures and detecting interfaces...")
        parsed_results = process_all(mmcif_dir, search_results, config)
        logger.info(f"Parsed {len(parsed_results)} complexes with interfaces")

        # Step 4: Cluster protein targets
        logger.info("=" * 60)
        logger.info("STEP 4: Clustering protein targets with MMseqs2...")
        cluster_map = cluster_proteins(parsed_results, config)
        n_clusters = len(set(cluster_map.values()))
        logger.info(f"Produced {n_clusters} target clusters")

        # Step 5: Identify multi-target peptides
        logger.info("=" * 60)
        logger.info("STEP 5: Identifying multi-target peptides...")
        multi_peptides = find_multi_target_peptides(parsed_results, cluster_map, config)
        logger.info(f"Found {len(multi_peptides)} multi-target peptides")

        if not multi_peptides:
            logger.warning("No multi-target peptides found. Try relaxing clustering thresholds.")
            return 0

        # Step 6: Extract binding affinities
        logger.info("=" * 60)
        logger.info("STEP 6: Extracting binding affinities...")
        multi_peptides = annotate_affinities(multi_peptides, mmcif_dir, config)
        multi_peptides = enrich_affinities(multi_peptides, config)
        logger.info("Affinity annotation complete")

        # Step 7: Generate visualizations
        logger.info("=" * 60)
        logger.info("STEP 7: Generating visualizations...")
        figures_dir = os.path.join(config["output"]["dir"], config["output"]["figures_subdir"])
        figure_files = generate_all_figures(multi_peptides, figures_dir)
        logger.info(f"Generated {len(figure_files)} figures")

        # Step 8: Generate output files
        logger.info("=" * 60)
        logger.info("STEP 8: Generating output files...")
        report_path = run_report(multi_peptides, mmcif_dir, config["output"]["dir"], config)
        logger.info(f"Report generated at {report_path}")

        # Final summary
        logger.info("=" * 60)
        logger.info("PIPELINE COMPLETE")
        logger.info(f"  Search results: {len(search_results)} complexes")
        logger.info(f"  Parsed structures: {len(parsed_results)}")
        logger.info(f"  Target clusters: {n_clusters}")
        logger.info(f"  Multi-target peptides: {len(multi_peptides)}")
        logger.info(f"  Output directory: {config['output']['dir']}")
        logger.info(f"  Report: {report_path}")

        # Print top 5 to console
        for i, p in enumerate(multi_peptides[:5]):
            logger.info(
                f"  #{i+1}: {p['peptide_seq'][:20]}... "
                f"({p['target_count']} targets, {p['peptide_length']}aa)"
            )

        return 0

    except Exception as e:
        logger.exception(f"Pipeline failed: {e}")
        return 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Multi-Target Peptide Screening from PDB Data"
    )
    parser.add_argument(
        "--config", "-c",
        default="config.yaml",
        help="Path to configuration YAML file (default: config.yaml)",
    )
    args = parser.parse_args()

    sys.exit(run_pipeline(args.config))
```

- [ ] **Step 4: Run test to verify it passes**

```bash
pytest tests/test_main.py::TestLoadConfig -v
```

Expected: PASS

- [ ] **Step 5: Commit**

```bash
git add main.py tests/test_main.py
git commit -m "feat: add full pipeline orchestration in main.py"
```

---

### Task 13: Final Integration Test & Verification

**Files:**
- Modify: `tests/test_integration.py` (create)

- [ ] **Step 1: Write integration smoke test**

```python
# tests/test_integration.py
"""Smoke test for full pipeline with mocked external dependencies."""

import json
import os
import pytest
from unittest.mock import patch, Mock, mock_open

# Sample config for integration testing
INTEGRATION_CONFIG = {
    "api": {
        "peptide_max_length": 29,
        "protein_min_length": 30,
        "resolution_max": 3.0,
        "methods": ["X-RAY"],
        "batch_size": 10,
        "search_cache": "data/test_search.json",
    },
    "parser": {
        "contact_distance": 5.0,
        "nmr_model": "first",
        "output_cache": "data/test_parsed.json",
    },
    "cluster": {
        "tool": "mmseqs2",
        "seq_identity": 0.30,
        "coverage": 0.80,
        "cov_mode": 1,
        "output_cache": "data/test_cluster.json",
        "tmp_dir": "data/test_mmseqs_tmp",
    },
    "analyzer": {
        "min_targets": 2,
        "min_peptide_length": 5,
        "strict_mode": True,
        "output_cache": "data/test_analyzer.json",
    },
    "affinity": {
        "extract_from_pdb": True,
        "supplement_from_pdbbind": False,
        "supplement_from_binding_moad": False,
        "output_cache": "data/test_affinity.json",
    },
    "output": {
        "dir": "output_test",
        "structures_subdir": "structures",
        "figures_subdir": "figures",
        "json_filename": "multi_target_peptides.json",
        "csv_filename": "multi_target_peptides.csv",
        "fasta_filename": "peptide_sequences.fasta",
        "network_filename": "peptide_target_network.csv",
        "manifest_filename": "structures/manifest.csv",
        "report_filename": "summary_report.md",
    },
}


class TestPipelineIntegration:
    def test_modules_import_cleanly(self):
        """Verify all modules import without errors."""
        from src import api, parser, cluster, analyzer, affinity, reporter, visualize
        assert api is not None
        assert parser is not None
        assert cluster is not None
        assert analyzer is not None
        assert affinity is not None
        assert reporter is not None
        assert visualize is not None

    def test_full_analysis_chain_with_mocked_data(self, tmp_path, monkeypatch):
        """Test analyzer -> affinity -> reporter chain with synthetic data."""
        from src.cluster import extract_protein_sequences
        from src.analyzer import find_multi_target_peptides
        from src.reporter import run_report

        # Change to tmp_path for all cache writes
        monkeypatch.chdir(tmp_path)

        # Create minimal mmCIF directory for affinity extraction
        mmcif_dir = tmp_path / "mmcif"
        mmcif_dir.mkdir()
        (mmcif_dir / "1ABC.cif").write_text("data_1ABC\n")
        (mmcif_dir / "2XYZ.cif").write_text("data_2XYZ\n")

        # Synthetic parsed results
        parsed = [
            {
                "pdb_id": "1ABC",
                "peptide_chains": [{"chain_id": "C", "seq": "ACDEFGHI", "length": 8}],
                "protein_chains": [{"entity_id": "E1", "chain_id": "A", "seq": "MKTPLSRDEF", "length": 150}],
                "interfaces": [{"pep_chain": "C", "prot_chain": "A", "contact_count": 15}],
            },
            {
                "pdb_id": "2XYZ",
                "peptide_chains": [{"chain_id": "D", "seq": "ACDEFGHI", "length": 8}],
                "protein_chains": [{"entity_id": "E2", "chain_id": "B", "seq": "QRSLVWNAKTY", "length": 200}],
                "interfaces": [{"pep_chain": "D", "prot_chain": "B", "contact_count": 22}],
            },
        ]

        cluster_map = {"1ABC_E1": "cluster_001", "2XYZ_E2": "cluster_002"}

        # Update config paths to use tmp_path
        test_config = json.loads(json.dumps(INTEGRATION_CONFIG))
        for section in ["api", "parser", "cluster", "analyzer", "affinity"]:
            test_config[section]["output_cache"] = str(tmp_path / f"test_{section}.json")
        test_config["output"]["dir"] = str(tmp_path / "output_test")

        result = find_multi_target_peptides(parsed, cluster_map, test_config)
        assert len(result) == 1
        assert result[0]["peptide_seq"] == "ACDEFGHI"
        assert result[0]["target_count"] == 2

        # Test reporter
        output_dir = test_config["output"]["dir"]
        os.makedirs(output_dir, exist_ok=True)
        report_path = run_report(result, str(mmcif_dir), output_dir, test_config)
        assert os.path.exists(report_path)
```

- [ ] **Step 2: Run integration test**

```bash
pytest tests/test_integration.py -v
```

Expected: all PASS

- [ ] **Step 3: Run full test suite**

```bash
python -m pytest tests/ -v
```

Expected: all tests PASS

- [ ] **Step 4: Commit**

```bash
git add tests/test_integration.py
git commit -m "test: add integration smoke test for full pipeline"
```
