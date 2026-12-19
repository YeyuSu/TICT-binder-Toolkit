"""Wire candidate sites to Gly mutations and prediction inputs.

Chain ids come from the caller. This module does not choose sites or scores.
AlphaFold 3 for the paper is 3.0.1. Its PAPD block is templates/template_PAPdscan.json.
"""

import csv
import json
import shutil
from pathlib import Path

AF3_VERSION = "3.0.1"


BINDER_TOKEN = "__BINDER__"


def load_chains(path: Path) -> dict:
    """Read the flat chains.yaml used by scripts/reproduce.sh."""
    data = {}
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line or ":" not in line:
            continue
        key, value = line.split(":", 1)
        data[key.strip()] = value.strip().strip("'\"")
    required = ("structure_id", "binder_chain", "mode", "site_rule", "cutoff")
    missing = [key for key in required if not data.get(key)]
    if missing:
        raise ValueError(f"chains file missing {missing}")
    return data


LIGAND_TOKEN = "__LIGAND__"


def render_covalent_template(template_path: Path, binder_chain: str, ligand_chain: str = "C") -> str:
    """Fill binder and ligand chain ids. The bond remains PAPDL C13 to CA."""
    text = Path(template_path).read_text(encoding="utf-8")
    if BINDER_TOKEN not in text:
        raise ValueError(f"{template_path} has no {BINDER_TOKEN} placeholder")
    if not binder_chain or len(binder_chain) != 1 or not binder_chain.isalpha():
        raise ValueError("binder_chain must be a single letter")
    ligand = ligand_chain.upper()
    if LIGAND_TOKEN in text:
        text = text.replace(LIGAND_TOKEN, ligand)
    return text.replace(BINDER_TOKEN, binder_chain.upper())


def ligand_chain_id(occupied) -> str:
    """Chain id for PAPDGLY. Prefer C. Otherwise the first free letter.

    The bond stays PAPDGLY C13 to the binder glycine CA. Only the chain
    letter changes, so it does not collide with the binder or the partners.
    """
    used = {str(chain).upper() for chain in occupied if chain}
    if "C" not in used:
        return "C"
    for letter in "ABCDEFGHIJKLMNOPQRSTUVWXYZ":
        if letter not in used:
            return letter
    raise ValueError("No free single-letter chain ID available for the PAPD ligand")


def _protein_entry(chain_id: str, sequence: str) -> dict:
    return {
        "protein": {
            "id": chain_id,
            "sequence": sequence,
            "modifications": [],
            "unpairedMsa": "",
            "pairedMsa": "",
            "templates": [],
        }
    }


def render_af3_job(
    template_path: Path,
    sequence: str,
    residue_number: int,
    name: str,
    binder_chain: str = "B",
    partners: list = None,
    ligand_chain: str = None,
) -> str:
    """Fill one AlphaFold 3 PAPD-scan job from the supplied template.

    The userCCD block is copied unchanged. partners, when given, are extra
    protein chains placed before the binder. The monomer job omits them.
    """
    job = json.loads(Path(template_path).read_text(encoding="utf-8"))
    protein = job["sequences"][0]["protein"]
    bond = job["bondedAtomPairs"][0][0]
    chain = binder_chain.upper()
    if len(chain) != 1 or not chain.isalpha():
        raise ValueError("binder_chain must be a single letter")
    protein["id"] = chain
    protein["sequence"] = sequence
    bond[0] = chain
    bond[1] = int(residue_number)
    job["name"] = name
    if partners:
        job["sequences"] = [_protein_entry(item["id"], item["sequence"]) for item in partners] + job["sequences"]
    occupied = [chain] + [item["id"] for item in (partners or [])]
    ligand_chain = (ligand_chain or ligand_chain_id(occupied)).upper()
    for entry in job["sequences"]:
        ligand = entry.get("ligand")
        if ligand is not None:
            ligand["id"] = ligand_chain
    job["bondedAtomPairs"][0][1][0] = ligand_chain
    return json.dumps(job, indent=2, ensure_ascii=False) + "\n"


def sequence_index(cif_file: Path, chain_id: str, residue_number: int) -> int:
    """1-based position of a CIF residue in that chain's sequence.

    AlphaFold 3 bondedAtomPairs uses this index, not the author residue number.
    """
    from tict_toolkit.utils.cif_parser import parse_cif_sequence
    info = parse_cif_sequence(Path(cif_file), chain_id.upper())
    if not info or residue_number not in info["residue_numbers"]:
        raise ValueError(
            f"Residue {residue_number} was not found in chain {chain_id}; "
            "cannot map to a 1-based AlphaFold 3 sequence index."
        )
    return info["residue_numbers"].index(residue_number) + 1


def partner_sequences(cif_file: Path, chains: dict) -> list:
    """Read partner-chain sequences from the complex. Skips chains with no sequence."""
    from tict_toolkit.utils.cif_parser import parse_cif_sequence
    found = []
    for chain_id in partner_chain_list(chains):
        info = parse_cif_sequence(Path(cif_file), chain_id.upper())
        if info and info.get("sequence"):
            found.append({"id": chain_id.upper(), "sequence": info["sequence"]})
    return found


def pymol_on_path() -> bool:
    return shutil.which("pymol") is not None


def partner_chain_list(chains: dict) -> list:
    raw = chains.get("partner_chains", "")
    return [part.strip() for part in raw.replace(",", " ").split() if part.strip()]


def select_sites(cif_file: Path, chains: dict) -> list:
    """Select PAPD sites on one complex. Requires PyMOL for the geometry."""
    if not pymol_on_path():
        raise RuntimeError(
            "PyMOL was not found on PATH. Both interface and proximity site selection require pymol. "
            "Install PyMOL and retry, or pass a precomputed candidates CSV."
        )
    binder = chains["binder_chain"].upper()
    partners = [chain.upper() for chain in partner_chain_list(chains)]
    cutoff = float(chains["cutoff"])
    rule = chains["site_rule"]
    cif_file = Path(cif_file)
    if rule == "interface":
        from tict_toolkit.analysis.interface_residues import analyze_single_interface
        rows = analyze_single_interface(cif_file, [binder], cutoff, partners or None)
    elif rule == "proximity":
        from tict_toolkit.analysis.proximity_residues import analyze_single_proximity
        targets = partners or ["A"]
        chosen = {}
        for partner in targets:
            found = analyze_single_proximity(cif_file, partner, binder, cutoff) or []
            for row in found:
                key = (row.get("chain", binder), int(row["residue_number"]))
                previous = chosen.get(key)
                distance = row.get("distance")
                if previous is None or (
                    distance is not None and distance < previous.get("distance", 1e9)
                ):
                    chosen[key] = row
        rows = list(chosen.values())
    else:
        raise ValueError(f"site_rule must be 'interface' or 'proximity', got {rule!r}")
    if not rows:
        raise RuntimeError(f"No sites selected from {cif_file.name}. Check chain IDs and cutoff.")
    return rows


def write_candidate_csv(rows: list, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["binder_id", "chain", "residue_number", "residue_type", "dASA", "distance"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
