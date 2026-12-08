"""This program against the old tool on real Skyline reports. Not run in CI.

Point QUANT_TABLES_REAL_REPORTS at a directory; every `*precursor_quality.report.tsv`
below it (the QC report of the workflow, which has the columns both tools need) is used
once per distinct content:

    QUANT_TABLES_REAL_REPORTS=~/nf-skyline-dia-ms-test/out .venv/bin/pytest -m real

The precursor tables must hold the same values, and the protein tables too, with the two
exceptions that the corpus lists: a precursor without a result in any replicate has a row
only here, and a protein under which the report lists a precursor more than once has the
precursor counted once here and once per line by the old tool.
"""

from __future__ import annotations

import csv
import hashlib
import os
from pathlib import Path

import pytest
from conftest import LOOP, collect, need_docker
from helpers import (
    OLD_IMAGE,
    OLD_PRECURSOR_FILE,
    OLD_PROTEIN_FILE,
    build,
    differences,
    docker_run,
    new_cells,
    old_cells,
    render,
    write_old_tool_inputs,
)

pytestmark = pytest.mark.real

ROOT = os.environ.get("QUANT_TABLES_REAL_REPORTS")


def _distinct_reports() -> list[Path]:
    if not ROOT:
        return []
    seen: dict[str, Path] = {}
    for path in sorted(Path(ROOT).expanduser().rglob("*precursor_quality.report.tsv")):
        if "work" in path.parts:
            continue
        digest = hashlib.md5(path.read_bytes()).hexdigest()
        seen.setdefault(digest, path)
    return sorted(seen.values())


REPORTS = _distinct_reports()


def _name(path: Path) -> str:
    relative = path.relative_to(Path(ROOT).expanduser())
    return "__".join([*relative.parts[:-1], path.name.removesuffix(".report.tsv")])


@pytest.fixture(scope="session")
def old_tool_on_real_reports(tmp_path_factory):
    if not REPORTS:
        pytest.skip("set QUANT_TABLES_REAL_REPORTS to a directory of Skyline reports")
    need_docker()
    root = tmp_path_factory.mktemp("real")
    for path in REPORTS:
        write_old_tool_inputs([path.read_bytes()], root / _name(path))
    done = docker_run(OLD_IMAGE, root, LOOP, timeout=6 * 3600)
    assert done.returncode == 0, done.stderr
    return collect(root, [_name(path) for path in REPORTS])


def read_for_the_exceptions(path: Path) -> tuple[set[str], set[tuple[str, str, str]]]:
    """Proteins under which a precursor is listed more than once in a replicate, and
    precursor rows (protein, sequence, charge) that have no line with a replicate."""
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        seen: set[tuple[str, ...]] = set()
        repeated: set[str] = set()
        with_replicate: set[tuple[str, str, str]] = set()
        rows: set[tuple[str, str, str]] = set()
        for line in reader:
            row = (line["ProteinName"], line["ModifiedSequence"], line["PrecursorCharge"])
            rows.add(row)
            if line["ReplicateName"] in ("", "#N/A"):
                continue
            with_replicate.add(row)
            key = (*row, line["ReplicateName"])
            if key in seen:
                repeated.add(line["ProteinName"])
            seen.add(key)
    return repeated, rows - with_replicate


@pytest.mark.parametrize("path", REPORTS, ids=_name)
def test_same_values_as_the_old_tool_on_a_real_report(path, old_tool_on_real_reports):
    status, log, directory = old_tool_on_real_reports[_name(path)]
    assert status == 0, "the old tool stopped:\n" + "\n".join(log.splitlines()[-8:])
    old_precursors, old_proteins = old_cells(
        (directory / OLD_PRECURSOR_FILE).read_text(encoding="utf-8"),
        (directory / OLD_PROTEIN_FILE).read_text(encoding="utf-8"),
    )
    tables = build([path])
    new_precursors, new_proteins = new_cells(*render(tables))
    assert tables.n_precursor_rows > 0
    repeated, without_replicate = read_for_the_exceptions(path)
    assert bool(repeated) == bool(tables.repeated_lines)
    assert bool(without_replicate) == bool(tables.lines_without_replicate)

    # Precursors: the same, but for the rows that the old tool leaves out.
    only_here = set(new_precursors) - set(old_precursors)
    assert only_here == without_replicate
    assert all(value is None for row in only_here for value in new_precursors[row].values())
    shared = {row: cells for row, cells in new_precursors.items() if row not in only_here}
    assert not differences(shared, old_precursors)

    # Proteins: the same, but for those the old tool counts a precursor twice for, and
    # those that have no precursor with a replicate.
    proteins_only_here = {key for key in new_proteins if key not in old_proteins}
    assert proteins_only_here == {
        (protein,)
        for protein in {row[0] for row in new_precursors}
        if all(row in without_replicate for row in new_precursors if row[0] == protein)
    }
    assert set(old_proteins) <= set(new_proteins)
    comparable = {
        key: row
        for key, row in new_proteins.items()
        if key[0] not in repeated and key not in proteins_only_here
    }
    assert not differences(comparable, {key: old_proteins[key] for key in comparable})
