"""mmCIF structure parser — chain classification and interface detection."""

import logging
import math
import os
import re
from collections import defaultdict

# Standard three-letter amino acid codes for sequence length heuristics
_THREE_LETTER_CODES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
    "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "ASX", "GLX", "SEC", "PYL",
}

logger = logging.getLogger(__name__)

# Mapping from mmCIF column names to internal atom dict keys
_ATOM_FIELD_MAP = {
    "group_PDB": ("group", None),
    "id": ("id", None),
    "label_atom_id": ("atom_id", None),
    "label_comp_id": ("comp_id", None),
    "label_asym_id": ("asym_id", None),
    "label_entity_id": ("entity_id", None),
    "Cartn_x": ("x", float),
    "Cartn_y": ("y", float),
    "Cartn_z": ("z", float),
}


def _compute_seq_length(seq: str) -> int:
    """Determine the number of residues in a sequence string.

    Handles both one-letter codes (e.g. 'AAAA') and three-letter codes
    (e.g. 'ALAALAALA') by detecting the format.
    """
    if not seq:
        return 0
    # If all uppercase letters and length is a multiple of 3,
    # check if it uses three-letter amino acid codes.
    if len(seq) % 3 == 0 and seq.isalpha() and seq.isupper():
        chunks = {seq[i : i + 3] for i in range(0, len(seq), 3)}
        # If most chunks are known three-letter codes, count residues
        if chunks.issubset(_THREE_LETTER_CODES):
            return len(seq) // 3
    return len(seq)


def _parse_key_value_block(
    lines: list,
    prefix: str,
    record_sep: str = "#",
    value_transform: dict | None = None,
) -> list[dict]:
    """Parse a key-value style mmCIF block into records.

    Handles the non-loop format where each line is ``_prefix.key value``
    and records are separated by ``#``.

    Args:
        lines: all lines from the file
        prefix: mmCIF category prefix (e.g. "_atom_site", "_entity_poly")
        record_sep: line content that separates records
        value_transform: optional dict mapping short key names to (internal_key, converter) pairs

    Returns:
        list of dicts, each dict being one record
    """
    records = []
    current = {}
    in_section = False

    for line in lines:
        stripped = line.strip()

        if not in_section:
            if stripped.startswith(prefix + "."):
                in_section = True
            else:
                continue

        if stripped == record_sep:
            if current:
                records.append(current)
                current = {}
            continue

        if stripped.startswith(prefix + "."):
            # Extract short key name after prefix
            dot_idx = stripped.index(".")
            rest = stripped[dot_idx + 1 :]
            key_part = rest.split()[0] if rest else ""
            # Extract value (everything after the key)
            val_part = rest[len(key_part) :].strip().strip("'").strip('"') if key_part else ""
            if key_part:
                if value_transform and key_part in value_transform:
                    internal_key, converter = value_transform[key_part]
                    if converter:
                        try:
                            current[internal_key] = converter(val_part)
                        except (ValueError, TypeError):
                            current[internal_key] = val_part
                    else:
                        current[internal_key] = val_part
                else:
                    current[key_part] = val_part
        elif not stripped:
            # Empty line — end of section
            if current:
                records.append(current)
                current = {}
            break

    # Flush last record
    if current:
        records.append(current)

    return records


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

    # --- Scalar fields ---
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("_entry.id"):
            data["pdb_id"] = stripped.split()[-1].strip('"').strip("'")
        elif stripped.startswith("_struct.title"):
            data["title"] = " ".join(stripped.split()[1:]).strip('"').strip("'")
        elif stripped.startswith("_refine.ls_d_res_high"):
            try:
                data["resolution"] = float(stripped.split()[-1])
            except ValueError:
                pass
        elif stripped.startswith("_exptl.method"):
            data["method"] = " ".join(stripped.split()[1:]).strip('"').strip("'")

    # --- Entity poly records ---
    entity_records = _parse_key_value_block(
        lines,
        "_entity_poly",
        value_transform={
            "entity_id": ("entity_id", None),
            "type": ("type", None),
            "pdbx_seq_one_letter_code": ("seq", None),
        },
    )
    for rec in entity_records:
        eid = rec.get("entity_id", "")
        seq = rec.get("seq", "")
        data["entities"][eid] = {
            "seq": seq,
            "length": _compute_seq_length(seq),
        }

    # --- Struct asym records ---
    asym_records = _parse_key_value_block(
        lines,
        "_struct_asym",
        value_transform={
            "id": ("id", None),
            "entity_id": ("entity_id", None),
        },
    )
    for rec in asym_records:
        data["asym_map"][rec.get("id", "")] = rec.get("entity_id", "")

    # --- Atom site records ---
    atom_records = _parse_key_value_block(
        lines,
        "_atom_site",
        value_transform=_ATOM_FIELD_MAP,
    )
    for rec in atom_records:
        # Ensure all coordinate fields exist
        atom = {
            "group": rec.get("group", ""),
            "id": rec.get("id", ""),
            "atom_id": rec.get("atom_id", ""),
            "comp_id": rec.get("comp_id", ""),
            "asym_id": rec.get("asym_id", ""),
            "entity_id": rec.get("entity_id", ""),
            "x": rec.get("x", 0.0) if isinstance(rec.get("x"), (int, float)) else 0.0,
            "y": rec.get("y", 0.0) if isinstance(rec.get("y"), (int, float)) else 0.0,
            "z": rec.get("z", 0.0) if isinstance(rec.get("z"), (int, float)) else 0.0,
        }
        data["atoms"].append(atom)

    return data


def _find_loop_columns(lines: list, prefix: str) -> tuple[list[str], int]:
    """Find column keys and start index for a loop_-style mmCIF section."""
    columns = []
    start = -1
    for i, line in enumerate(lines):
        stripped = line.strip()
        if stripped == f"loop_" and i + 1 < len(lines) and lines[i + 1].strip().startswith(prefix):
            start = i + 1
            break
    if start < 0:
        return [], -1
    for j in range(start, len(lines)):
        stripped = lines[j].strip()
        if stripped.startswith(prefix + "."):
            columns.append(stripped.split(".")[1].split()[0])
        else:
            return columns, j
    return columns, len(lines)


def _parse_atom_site_loop(lines: list, data: dict):
    """Fallback: parse atom_site loop_-style (common in real PDB mmCIF files)."""
    columns, start = _find_loop_columns(lines, "_atom_site")
    if not columns:
        return
    for j in range(start, len(lines)):
        stripped = lines[j].strip()
        if not stripped or stripped.startswith("#") or stripped.startswith("_") or stripped.startswith("loop_"):
            break
        parts = stripped.split()
        if len(parts) >= 6:
            atom = {
                "group": parts[0],
                "id": parts[1],
                "atom_id": parts[2] if len(parts) > 2 else "",
                "comp_id": parts[3] if len(parts) > 3 else "",
                "asym_id": parts[4] if len(parts) > 4 else "",
                "entity_id": parts[5] if len(parts) > 5 else "",
                "x": 0.0,
                "y": 0.0,
                "z": 0.0,
            }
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
