"""The command line beyond what the corpus covers: wrong calls and the console text."""

from __future__ import annotations

import os
import subprocess
import sys

import pytest
from corpus import P1, report

from quant_tables import __version__
from quant_tables.cli import EXIT_FAILED, EXIT_OK, PRECURSOR_FILE, PROTEIN_FILE, main

REPORT = report((*P1, "AAK", "2", "rep1", "3"))


def run(args, cwd, **env):
    return subprocess.run(
        [sys.executable, "-m", "quant_tables", *args],
        cwd=cwd,
        capture_output=True,
        text=True,
        encoding="utf-8",
        env={**os.environ, **env},
        timeout=60,
    )


def test_version(tmp_path):
    done = run(["--version"], tmp_path)
    assert done.returncode == 0
    assert done.stdout.strip() == f"quant-tables {__version__}"


def test_no_report_is_a_usage_error(tmp_path):
    done = run([], tmp_path)
    assert done.returncode == EXIT_FAILED
    assert "--report" in done.stderr


def test_a_report_that_is_not_there(tmp_path):
    done = run(["--report", "nowhere.tsv"], tmp_path)
    assert done.returncode == EXIT_FAILED
    assert "'nowhere.tsv' does not exist" in done.stderr
    assert "Traceback" not in done.stderr


def test_the_same_report_twice(tmp_path):
    (tmp_path / "a.tsv").write_bytes(REPORT)
    os.symlink(tmp_path / "a.tsv", tmp_path / "b.tsv")
    done = run(["--report", "a.tsv", "--report", "b.tsv"], tmp_path)
    assert done.returncode == EXIT_FAILED
    assert "was given twice" in done.stderr


def test_output_directory_that_cannot_be_made(tmp_path):
    (tmp_path / "a.tsv").write_bytes(REPORT)
    (tmp_path / "taken").write_text("a file, not a directory")
    done = run(["--report", "a.tsv", "--output-dir", "taken"], tmp_path)
    assert done.returncode == EXIT_FAILED
    assert "cannot write to 'taken'" in done.stderr
    assert "Traceback" not in done.stderr


def test_default_output_directory_is_the_current_one(tmp_path):
    (tmp_path / "a.tsv").write_bytes(REPORT)
    done = run(["--report", "a.tsv"], tmp_path)
    assert done.returncode == EXIT_OK, done.stderr
    assert (tmp_path / PRECURSOR_FILE).is_file()
    assert (tmp_path / PROTEIN_FILE).is_file()


def test_the_console_says_what_was_written(tmp_path):
    (tmp_path / "a.tsv").write_bytes(REPORT)
    done = run(["--report", "a.tsv", "--output-dir", "out"], tmp_path)
    assert done.returncode == EXIT_OK
    assert (
        "Quantity tables from 1 Skyline report: 1 replicate, 1 protein, 1 precursor row."
        in done.stdout
    )
    assert PRECURSOR_FILE in done.stdout
    assert PROTEIN_FILE in done.stdout


def test_names_with_spaces_and_quotes(tmp_path):
    name = 'my report\'s "final".tsv'
    (tmp_path / name).write_bytes(REPORT)
    done = run(["--report", name, "--output-dir", "my tables"], tmp_path)
    assert done.returncode == EXIT_OK, done.stderr
    assert (tmp_path / "my tables" / PRECURSOR_FILE).is_file()


def test_a_console_that_cannot_show_a_name(tmp_path):
    """A replicate name outside the console's character set is escaped, not a crash."""
    data = report((*P1, "AAK", "2", "µ", "1"))
    (tmp_path / "a.tsv").write_bytes(data)
    (tmp_path / "b.tsv").write_bytes(data)
    done = subprocess.run(
        [sys.executable, "-m", "quant_tables", "--report", "a.tsv", "--report", "b.tsv"],
        cwd=tmp_path,
        capture_output=True,
        env={**os.environ, "PYTHONIOENCODING": "ascii", "LC_ALL": "C"},
        timeout=60,
    )
    assert done.returncode == 1
    assert b"\\xb5" in done.stderr
    assert b"Traceback" not in done.stderr


def test_an_internal_error_is_called_one(tmp_path, monkeypatch, capsys):
    (tmp_path / "a.tsv").write_bytes(REPORT)

    def broken(*_args, **_kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr("quant_tables.cli.read_report", broken)
    status = main(["--report", str(tmp_path / "a.tsv"), "--output-dir", str(tmp_path / "out")])
    assert status == EXIT_FAILED
    assert "internal error" in capsys.readouterr().err


@pytest.mark.skipif(os.geteuid() == 0, reason="root can read any file")
def test_a_report_that_cannot_be_read(tmp_path):
    (tmp_path / "a.tsv").write_bytes(REPORT)
    (tmp_path / "a.tsv").chmod(0)
    done = run(["--report", "a.tsv"], tmp_path)
    assert done.returncode == EXIT_FAILED
    assert "cannot read the report" in done.stderr
