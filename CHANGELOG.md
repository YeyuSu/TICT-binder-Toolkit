# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2.1.2] - 2026-12-23

### Fixed
- Fixed `find_json_files` in `tict_toolkit/scoring/unified_analysis_runner.py` to support single-job AF3 directories and prefer per-sample `seed-*_sample-*/*summary_confidences.json` files without double-counting the top-level best-model copy.
- Added regression test in `tests/test_contract.py` and verified end-to-end on real AlphaFold 3 `PAPDGLY` prediction folders.

## [2.1.1] - 2026-12-23

### Added
- Replaced synthetic `examples/scoring/` fixture with real 28-site AlphaFold 3.0.1 metrics for `17_100_6m3myellow_model` (100% matched to Chain B in `examples/input/17_100_6m3myellow_model.cif`) and updated `expected_sites.csv` and README tables.
- Populated `CITATION.cff`, `README.md`, and `README_CN.md` with the published bioRxiv preprint citation, BibTeX entry, and badge (`10.64898/2026.12.19.775462`).
- Documented `dihedral1_mean_final` `[0°, 90°]` folding formula, `ipTM`/`pLDDT` pre-filtering distinction, `PAPDL.pkl` SHA-256 checksum, `template_PAPdscan.json` CCD `formula_weight` note, and `tict_gnn/configs/` template note.
- Added GitHub issue templates (`.github/ISSUE_TEMPLATE/bug_report.yml`, `feature_request.yml`).
- Added CI/CodeQL status badges, requirements/runtime summary, module & script map, example scoring output table, `TICT_GNN` input format reference, and troubleshooting FAQ to `README.md` and `README_CN.md`.
- Added repository overview schematic (`assets/overview.png`) and `TICT_GNN` architecture diagram (`tict_gnn/assets/tict_gnn_architecture.svg`).

### Fixed
- Updated `_extract_chain_b_sequence` in `tict_toolkit/scoring/unified_analysis_runner.py` to fall back to the first standard protein chain when Chain B is absent (e.g., single-chain monomer CIFs).
- Replaced bare `except:` with `except Exception:` in `tict_toolkit/analysis/interface_residues.py`.
- Omitted trailing `:?` placeholder from the `site` column in `scripts/score_sites.py` and `scripts/score_predictions.py` when `--binder-chain` is not provided.

## [2.1.0] - 2026-12-19

### Added
- Integrated **TICT_GNN** active-learning module under `tict_gnn/` for sparse pair-embedding GNN training and 5-fold ensemble screening.
- Added standalone `environment.tict_gnn.yml`.
- Added modern PEP 621 `pyproject.toml` packaging.
- Added `examples/scoring/` synthetic fixture so users can verify the scoring step without running AlphaFold 3.
- Added English primary `README.md`, `CONTRIBUTING.md`, `data/LIGAND.md`, `examples/input/README.md`, and `tict_toolkit/third_party/README.md`, alongside `README_CN.md`.

### Changed
- Synced package version to `2.1.0` in `tict_toolkit/__init__.py` and `pyproject.toml`.
- Updated `requirements.txt` to match runtime dependencies (including `scipy`, `psutil`, and `tqdm`).
- Consolidated and modernized GitHub Actions workflows (`.github/workflows/test.yml`, `release.yml`, `codeql.yml`) and removed failing-silently `|| true` guards.
- Translated key CLI error messages in `tict_toolkit/pipeline.py`, `scripts/reproduce.sh`, and `scripts/score_predictions.py` to English.
- Updated `tict_toolkit/scoring/weighted_sigmoid.py` docstring and removed duplicate `__all__` in `tict_toolkit/__init__.py`.

### Removed
- Removed `test_run_log.txt`, `TICT-binder-Toolkit.code-workspace`, `setup.py`, `.github/workflows/lint.yml`, and `archive/` (legacy v1 scripts and internal git notes remain accessible in Git history at tags `v1.0.0` and `v2.0.0`).
- Removed internal `tict_gnn/docs/github_setup.md`.

## [2.0.0] - 2026-12-19

### Added
- One-command reproducible PAPD-site workflow (`scripts/reproduce.sh`, `scripts/propose_sites.py`, `scripts/score_predictions.py`).
- AlphaFold 3.0.1 `PAPDGLY` input template (`templates/template_PAPdscan.json`) and automatic ligand chain collision avoidance.
- Equal-weight six-sigmoid scoring (`tict_toolkit/scoring/weighted_sigmoid.py`).
- Example binder–target complex (`examples/input/17_100_6m3myellow_model.cif`) and `CITATION.cff` skeleton.

## [1.0.0] - 2025-02-05

### Added
- Initial modular refactoring of `tict_toolkit` (`filtering`, `analysis`, `mutation`, `yaml_generator`, `utils`), CLI scripts, tests, and CI workflows.
