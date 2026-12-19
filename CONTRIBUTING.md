# Contributing to TICT-binder-Toolkit

Thank you for your interest in contributing to **TICT-binder-Toolkit**!

## Development Setup

```bash
git clone https://github.com/YeyuSu/TICT-binder-Toolkit.git
cd TICT-binder-Toolkit
```

For the core PAPD-site workflow:

```bash
conda env create -f environment.yml
conda activate papd-sites
pip install -e ".[dev]"
```

For the TICT_GNN active-learning module:

```bash
conda env create -f environment.tict_gnn.yml
conda activate tict_gnn
pip install -e tict_gnn/
```

## Development Workflow

1. Fork the repository and create a feature branch (`git checkout -b feature/your-feature`).
2. Follow PEP 8 (`max-line-length = 120`), add docstrings and type hints where practical.
3. Run tests and checks:
   ```bash
   pytest tests/ -v -m "not requires_pymol"
   flake8 tict_toolkit/ scripts/ tict_gnn/src/ tict_gnn/scripts/ tests/ --select=E9,F63,F7,F82
   ```
4. Update documentation (`README.md`, `README_CN.md`, or `tict_gnn/README.md`) as needed.
5. Open a Pull Request describing your changes and verification results.

## Reporting Issues

Please open an issue on [GitHub Issues](https://github.com/YeyuSu/TICT-binder-Toolkit/issues) with:
- A clear description of the bug or feature request
- Minimal steps to reproduce
- Environment details (OS, Python version, conda/pip packages, PyMOL/PyTorch versions if relevant)

## License

By contributing, you agree that your contributions will be licensed under the repository's [MIT License](LICENSE).
