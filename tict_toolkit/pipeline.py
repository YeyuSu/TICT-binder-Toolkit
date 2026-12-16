"""Wire candidate sites to Gly mutations and prediction inputs.

Chain ids come from the caller. This module does not choose sites or scores.
AlphaFold 3 for the paper is 3.0.1. Its PAPD block is templates/template_PAPdscan.json.
"""

import json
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


def render_covalent_template(template_path: Path, binder_chain: str) -> str:
    """Fill the binder chain id into the covalent PAPDL template."""
    text = Path(template_path).read_text(encoding="utf-8")
    if BINDER_TOKEN not in text:
        raise ValueError(f"{template_path} has no {BINDER_TOKEN} placeholder")
    if not binder_chain or len(binder_chain) != 1 or not binder_chain.isalpha():
        raise ValueError("binder_chain must be a single letter")
    return text.replace(BINDER_TOKEN, binder_chain.upper())


def render_af3_job(
    template_path: Path,
    sequence: str,
    residue_number: int,
    name: str,
    binder_chain: str = "B",
) -> str:
    """Fill one AlphaFold 3 PAPD-scan job from the supplied template.

    The userCCD block is copied unchanged. Only the job name, binder
    sequence, binder chain id, and the bonded residue number are written.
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
    return json.dumps(job, indent=2, ensure_ascii=False) + "\n"
