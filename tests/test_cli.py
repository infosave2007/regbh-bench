"""CLI smoke tests for regbh-bench."""
from __future__ import annotations

import json

from regbh_bench.cli import main


def test_cli_json_commands(capsys) -> None:
    for args, key in (
        (["thermodynamics", "--json"], "M_remnant_Msun"),
        (["echoes", "--json"], "detectors"),
        (["census", "--json"], "events"),
        (["qpo", "--json"], "microquasars"),
        (["report", "--json"], "census"),
    ):
        rc = main(args)
        assert rc == 0
        payload = json.loads(capsys.readouterr().out)
        assert key in payload


def test_cli_text_outputs(capsys) -> None:
    assert main(["qpo"]) == 0
    out = capsys.readouterr().out
    assert "GRO_J1655_40" in out
