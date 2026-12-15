"""Wire candidate sites to Gly mutations and a covalent PAPDL YAML.

Chain ids come from the caller. This module does not choose sites or scores.
"""

from pathlib import Path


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
