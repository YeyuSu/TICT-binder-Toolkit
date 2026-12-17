#!/usr/bin/env python3
"""From one complex, write PAPD candidate sites and AlphaFold 3.0.1 inputs."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.mutation import generate_mutations
from tict_toolkit.pipeline import (
    ligand_chain_id,
    load_chains,
    partner_chain_list,
    partner_sequences,
    render_af3_job,
    render_covalent_template,
    select_sites,
    sequence_index,
    write_candidate_csv,
)
from tict_toolkit.yaml_generator import generate_yaml_from_mutations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("complex", type=Path, help="Binder–target complex, mmCIF")
    parser.add_argument("chains", type=Path, help="Chain roles, see examples/input/chains.yaml")
    parser.add_argument("--candidates", type=Path, default=None, help="Skip geometry and use this CSV")
    parser.add_argument("--output-dir", type=Path, default=Path("results/reproduce"))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()

    if not args.complex.is_file():
        raise SystemExit(f"找不到复合物: {args.complex}")
    chains = load_chains(args.chains)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    candidates = args.candidates
    if candidates is None:
        try:
            rows = select_sites(args.complex, chains)
        except RuntimeError as exc:
            raise SystemExit(str(exc))
        candidates = out / "candidates.csv"
        write_candidate_csv(rows, candidates)
        print(f"选出 {len(rows)} 个位点: {candidates.resolve()}")

    binder = chains["binder_chain"].upper()
    ligand = ligand_chain_id([binder] + [chain.upper() for chain in partner_chain_list(chains)])
    template = render_covalent_template(
        Path(__file__).resolve().parent.parent / "templates" / "papd_covalent.yaml",
        binder,
        ligand,
    )
    rendered = out / "papd_covalent.yaml"
    rendered.write_text(template, encoding="utf-8")

    mutations_csv = out / "mutations.csv"
    mutations, failed = generate_mutations(
        input_csv=candidates,
        cif_dir=args.complex.parent,
        output_csv=mutations_csv,
        max_workers=args.workers,
    )
    if failed:
        raise SystemExit(f"有 {len(failed)} 个结构没有生成突变: {failed}")
    if not mutations:
        raise SystemExit("没有生成突变。候选表里的 binder_id 需要等于复合物文件名（不含 .cif）。")

    af3_template = Path(__file__).resolve().parent.parent / "templates" / "template_PAPdscan.json"
    partners = partner_sequences(args.complex, chains)
    monomer_dir = out / "af3" / "monomer"
    complex_dir = out / "af3" / "complex"
    monomer_dir.mkdir(parents=True, exist_ok=True)
    if partners:
        complex_dir.mkdir(parents=True, exist_ok=True)
    else:
        print("复合物 CIF 里没有读到 partner_chains 的序列，只写出单体输入。")
    for row in mutations:
        try:
            bond_index = sequence_index(args.complex, binder, int(row["residue_number"]))
        except ValueError as exc:
            raise SystemExit(str(exc))
        monomer = render_af3_job(
            af3_template,
            row["mutated_sequence"],
            bond_index,
            row["mutation_id"],
            binder,
            ligand_chain=ligand,
        )
        (monomer_dir / f"{row['mutation_id']}.json").write_text(monomer, encoding="utf-8")
        if partners:
            complex_job = render_af3_job(
                af3_template,
                row["mutated_sequence"],
                bond_index,
                row["mutation_id"],
                binder,
                partners=partners,
                ligand_chain=ligand,
            )
            (complex_dir / f"{row['mutation_id']}.json").write_text(complex_job, encoding="utf-8")

    yaml_dir = out / "yaml"
    generate_yaml_from_mutations(
        mutations_csv=mutations_csv,
        template_file=rendered,
        output_dir=yaml_dir,
        target_chain=binder,
        residue_chain=binder,
        overwrite=True,
    )
    print(f"AlphaFold 3.0.1 单体输入: {monomer_dir.resolve()}")
    if partners:
        print(f"AlphaFold 3.0.1 复合物输入: {complex_dir.resolve()}")
    print(f"突变表: {mutations_csv.resolve()}")


if __name__ == "__main__":
    main()
