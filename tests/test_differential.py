"""This program against the tool whose tables it reproduces, on the corpus.

The old tool is `dia_qc parse` followed by `dia_qc db_export`, which is how the workflow
writes `precursors_wide_unnormalized.tsv` and `proteins_wide_unnormalized.tsv` with
`qc_report.export_tables`. On every case that gives tables the two must hold the same
rows, replicates and values, except where the case names the reason they do not
(`difference` in corpus.py). A difference nobody listed fails, and so does a listed one
that is no longer there: the list is the record of where the tables changed.

The layout is not compared. This program adds the accession and gene columns and names
its columns after Skyline's.
"""

from __future__ import annotations

import pytest
from corpus import ACCEPTED_CASES
from helpers import (
    OLD_PRECURSOR_FILE,
    OLD_PROTEIN_FILE,
    differences,
    new_cells,
    old_cells,
)

pytestmark = pytest.mark.docker


@pytest.mark.parametrize("case", ACCEPTED_CASES, ids=lambda case: case.name)
def test_same_values_as_the_old_tool(case, old_tool_runs):
    status, log, directory = old_tool_runs[case.name]
    tail = "\n".join(log.splitlines()[-8:])
    if status != 0:
        found = ["the old tool stops"]
    else:
        old_precursors, old_proteins = old_cells(
            (directory / OLD_PRECURSOR_FILE).read_text(encoding="utf-8"),
            (directory / OLD_PROTEIN_FILE).read_text(encoding="utf-8"),
        )
        new_precursors, new_proteins = new_cells(case.precursors, case.proteins, case.by_gene)
        found = [
            *(f"precursors: {d}" for d in differences(new_precursors, old_precursors)),
            *(f"proteins: {d}" for d in differences(new_proteins, old_proteins)),
        ]
    if case.difference is None:
        assert not found, (
            "the old tool's tables differ and the case names no reason:\n  "
            + "\n  ".join(found)
            + f"\nOld tool said:\n{tail}"
        )
    else:
        assert found, (
            f"the case says the tables differ ({case.difference}), but the old tool's "
            "tables hold the same values"
        )
