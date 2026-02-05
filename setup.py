"""
Setup script for TICT-binder-Toolkit
"""

from setuptools import setup, find_packages
from pathlib import Path

# Read README
readme_file = Path(__file__).parent / "README.md"
long_description = readme_file.read_text(encoding='utf-8') if readme_file.exists() else ""

# Read version
version_file = Path(__file__).parent / "tict_toolkit" / "__init__.py"
version = "1.0.0"
if version_file.exists():
    for line in version_file.read_text(encoding='utf-8').split('\n'):
        if line.startswith('__version__'):
            version = line.split('=')[1].strip().strip('"').strip("'")
            break

setup(
    name="tict-binder-toolkit",
    version=version,
    author="TICT-binder-Toolkit Contributors",
    description="A toolkit for protein binder design, filtering, and analysis",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/yourusername/TICT-binder-Toolkit",
    packages=find_packages(exclude=["tests", "tests.*", "archive", "archive.*"]),
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.7",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
    ],
    python_requires=">=3.7",
    install_requires=[
        "numpy>=1.20.0",
        "pandas>=1.3.0",
        "biopython>=1.79",
    ],
    extras_require={
        "dev": [
            "pytest>=7.0.0",
            "pytest-cov>=4.0.0",
            "flake8>=5.0.0",
            "pylint>=2.15.0",
        ],
        "progress": [
            "tqdm>=4.62.0",
        ],
        "cli": [
            "click>=8.0.0",
        ],
    },
    entry_points={
        "console_scripts": [
            "tict-filter=scripts.filter_binders:main",
            "tict-analyze=scripts.analyze_residues:main",
            "tict-mutate=scripts.generate_mutations:main",
            "tict-yaml=scripts.generate_yaml:main",
            "tict-results=scripts.analyze_results:main",
        ],
    },
    include_package_data=True,
    package_data={
        "tict_toolkit": ["data/*.pkl"],
    },
)
