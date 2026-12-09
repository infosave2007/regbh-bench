"""Verify README.md tables remain strictly synchronized with regbh-bench report."""
from __future__ import annotations

from pathlib import Path

from regbh_bench.cli import generate_markdown_report


def test_readme_benchmark_tables_match_live_code() -> None:
    readme_text = (Path(__file__).resolve().parent.parent / "README.md").read_text(encoding="utf-8")
    begin = "<!-- BEGIN:BENCHMARK_TABLES -->"
    end = "<!-- END:BENCHMARK_TABLES -->"
    assert begin in readme_text and end in readme_text
    section = readme_text.split(begin, 1)[1].split(end, 1)[0].strip()
    assert section == generate_markdown_report().strip()
