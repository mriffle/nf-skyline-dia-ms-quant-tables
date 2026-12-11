"""A report as Skyline really writes it with the workflow's template.

`tests/data/skyline_export.report.tsv` is the first 300 lines of the report that
SkylineCmd exported in a real run of the workflow (2026-12-08, public CPTAC data) with
its report definition (then the file `resources/quant_tables.skyr`, now written by the step
`SKYLINE_EXPORT_QUANT_REPORT` itself). If Skyline or the definition changes what the columns are
called, replace the file from a new run; these tests then say what the program makes of it.
"""

from __future__ import annotations

from pathlib import Path

from helpers import build, render

from quant_tables.report import OPTIONAL_COLUMNS, REQUIRED_COLUMNS

EXPORT = Path(__file__).parent / "data" / "skyline_export.report.tsv"


def test_the_template_exports_the_columns_the_program_reads():
    header = EXPORT.read_bytes().split(b"\r\n", 1)[0].decode("ascii").split("\t")
    assert sorted(header) == sorted(REQUIRED_COLUMNS + OPTIONAL_COLUMNS)


def test_tables_from_the_export():
    tables = build([EXPORT])
    assert tables.replicates == [
        "CPTAC_PDA_BioTEXT_DIA_JHU_C3L-02956_NAT_curls",
        "CPTAC_PDA_BioTEXT_DIA_JHU_C3N-02754_NAT_bulk",
        "CPTAC_PDA_BioTEXT_DIA_JHU_C3N-02996_Stroma_Tumor_curls",
    ]
    assert tables.n_precursor_rows == 100
    assert tables.repeated_lines == 0
    assert tables.lines_without_replicate == 0
    precursors, proteins = render(tables)
    rows = [line.split("\t") for line in precursors.splitlines()]
    (row,) = [row for row in rows if row[3] == "SDGIYIINLK"]
    # Accession and gene are filled in, and the areas are as Skyline wrote them.
    assert row[:5] == ["sp|A0A8I5KQE6|RPSA2_HUMAN", "A0A8I5KQE6", "RPSA2", "SDGIYIINLK", "2"]
    assert row[5:7] == ["9895928", "604845.375"]
    assert len(proteins.splitlines()) == tables.n_proteins + 1
