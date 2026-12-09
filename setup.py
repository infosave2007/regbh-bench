"""Compatibility shim for legacy setuptools < 61 installs."""
from setuptools import find_packages, setup

setup(
    name="regbh-bench",
    version="0.1.0",
    packages=find_packages(where="src"),
    package_dir={"": "src"},
    entry_points={"console_scripts": ["regbh-bench=regbh_bench.cli:main"]},
)
