"""Setup configuration for dna-commons package."""

from setuptools import setup, find_packages
from pathlib import Path

# Read the README file
readme_file = Path(__file__).parent / "README.md"
long_description = readme_file.read_text(encoding="utf-8") if readme_file.exists() else ""

setup(
    name="dna-commons",
    version="0.1.0",
    author="",  # TODO: Add author name
    author_email="",  # TODO: Add author email
    description="Shared library for DNA sequence analysis, validation, and thermodynamic calculations",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/miskiewiczm/dna-commons",
    packages=find_packages(exclude=["tests", "tests.*", "examples"]),
    package_data={
        'dna_commons.thermodynamics': ['*.json'],
    },
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
    ],
    python_requires=">=3.8",
    install_requires=[
        "primer3-py>=2.0.0",  # Optional, with graceful fallback in code
    ],
    extras_require={
        "dev": [
            "pytest>=7.0",
            "pytest-cov>=4.0",
        ],
    },
    include_package_data=True,
)
