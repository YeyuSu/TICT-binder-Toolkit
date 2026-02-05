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

# Read requirements
requirements_file = Path(__file__).parent / "requirements.txt"
requirements = []
if requirements_file.exists():
    requirements = [
        line.strip() 
        for line in requirements_file.read_text(encoding='utf-8').split('\n')
        if line.strip() and not line.startswith('#')
    ]

setup(
    name="tict-binder-toolkit",
    version=version,
    author="TICT-binder-Toolkit Contributors",
    description="A toolkit for protein binder design, filtering, and analysis",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/yourusername/TICT-binder-Toolkit",
    packages=find_packages(exclude=['tests', 'archive', 'examples']),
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
    install_requires=requirements,
    extras_require={
        "dev": [
            "pytest>=7.0.0",
            "pytest-cov>=4.0.0",
            "flake8>=5.0.0",
            "black>=22.0.0",
            "mypy>=0.991",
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
    zip_safe=False,
)

