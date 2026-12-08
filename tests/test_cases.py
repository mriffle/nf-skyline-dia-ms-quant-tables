"""The corpus through the library and through the command line."""

from __future__ import annotations

import pytest
from corpus import ACCEPTED_CASES, CASES, REJECTED_CASES
from helpers import read_outputs, run_command_line, run_library

from quant_tables.cli import EXIT_OK, EXIT_REJECTED
from quant_tables.report import ReportError


def test_case_names_are_unique():
    names = [case.name for case in CASES]
    assert len(names) == len(set(names))


@pytest.mark.parametrize("case", ACCEPTED_CASES, ids=lambda case: case.name)
def test_library_writes_the_tables(case, tmp_path):
    precursors, proteins = run_library(case, tmp_path)
    assert precursors == case.precursors
    assert proteins == case.proteins


@pytest.mark.parametrize("case", REJECTED_CASES, ids=lambda case: case.name)
def test_library_stops(case, tmp_path):
    with pytest.raises(ReportError) as stopped:
        run_library(case, tmp_path)
    for fragment in case.error:
        assert fragment in str(stopped.value)


@pytest.mark.parametrize("case", ACCEPTED_CASES, ids=lambda case: case.name)
def test_command_line_writes_the_tables(case, tmp_path):
    done = run_command_line(case, tmp_path)
    assert done.returncode == EXIT_OK, done.stderr
    assert read_outputs(tmp_path / "tables") == (case.precursors, case.proteins)
    for fragment in case.warnings:
        assert fragment in done.stderr
    if not case.warnings:
        assert done.stderr == ""
    assert "Traceback" not in done.stderr


@pytest.mark.parametrize("case", REJECTED_CASES, ids=lambda case: case.name)
def test_command_line_stops_and_writes_nothing(case, tmp_path):
    done = run_command_line(case, tmp_path)
    assert done.returncode == EXIT_REJECTED, done.stderr
    for fragment in case.error:
        assert fragment in done.stderr
    assert "No quantity tables were written" in done.stderr
    assert "Traceback" not in done.stderr
    assert not (tmp_path / "tables").exists()
