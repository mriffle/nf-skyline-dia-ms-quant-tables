"""Properties that hold for any report, checked on generated ones.

The generated run is a set of proteins, each with precursors, and a set of replicates
spread over one or more reports. Its lines are written in a random order, some of them
twice. The tables must be the ones a plain, slow reading of the same run gives, whatever
the order of the lines and however the replicates are spread over the reports.
"""

from __future__ import annotations

import csv
import io
import math
import tempfile
from pathlib import Path

from corpus import COLUMNS
from helpers import build, render
from hypothesis import given, settings
from hypothesis import strategies as st

from quant_tables.tables import format_number

names = st.text(alphabet="abc|_ ", min_size=1, max_size=3)
proteins = st.tuples(names, st.sampled_from(["", "A1", "A2"]), st.sampled_from(["", "G1"]))
precursors = st.tuples(st.sampled_from(["AAK", "BBK", "CCK", "DDK"]), st.sampled_from("23") | names)
areas = st.none() | st.floats(min_value=0, max_value=2.0**40, width=32) | st.just(0.1)


@st.composite
def runs(draw):
    """(reports, cells): reports is a list of lists of lines; cells maps
    (protein, sequence, charge) -> {replicate: area or None}."""
    rows = draw(st.lists(st.tuples(proteins, precursors), min_size=0, max_size=8, unique=True))
    replicates = draw(st.lists(st.text("rxyz019", min_size=1, max_size=3), max_size=5, unique=True))
    n_reports = draw(st.integers(min_value=1, max_value=3))
    home = {replicate: draw(st.integers(0, n_reports - 1)) for replicate in replicates}
    reports: list[list[tuple[str, ...]]] = [[] for _ in range(n_reports)]
    cells: dict[tuple, dict[str, float | None]] = {}
    for protein, (sequence, charge) in rows:
        values = cells.setdefault((protein, sequence, charge), {})
        for replicate in replicates:
            # A row is in a report only when the report's document has the precursor.
            if not draw(st.booleans()) and len(replicates) > 1:
                continue
            area = draw(areas)
            values[replicate] = area
            text = "#N/A" if area is None else draw(st.sampled_from([repr, "{:E}".format]))(area)
            if area is not None and float(text) != area:
                text = repr(area)
            line = (*protein, sequence, charge, replicate, text)
            reports[home[replicate]].extend([line] * draw(st.sampled_from([1, 1, 1, 2])))
    for lines in reports:
        draw(st.randoms()).shuffle(lines)
    # A row that is in no report does not exist; a replicate without a line neither.
    cells = {key: values for key, values in cells.items() if values}
    return reports, cells


def charge_order(charge: str):
    return (0, int(charge), "") if charge.isascii() and charge.isdigit() else (1, 0, charge)


def expected_tables(cells) -> tuple[list[list[str]], list[list[str]]]:
    replicates = sorted({replicate for values in cells.values() for replicate in values})

    def shown(value):
        return "" if value is None else format_number(value)

    precursor_rows = [
        [
            *protein,
            sequence,
            charge,
            *(shown(cells[protein, sequence, charge].get(r)) for r in replicates),
        ]
        for protein, sequence, charge in sorted(
            cells, key=lambda key: (key[0], key[1], charge_order(key[2]))
        )
    ]
    protein_rows = []
    for protein in sorted({key[0] for key in cells}):
        row = list(protein)
        for replicate in replicates:
            values = [
                values[replicate]
                for key, values in cells.items()
                if key[0] == protein and values.get(replicate) is not None
            ]
            row.append(format_number(math.fsum(values)) if values else "")
        protein_rows.append(row)
    return precursor_rows, protein_rows


def run(reports) -> tuple[list[list[str]], list[list[str]]]:
    with tempfile.TemporaryDirectory() as directory:
        paths = []
        for number, lines in enumerate(reports):
            path = Path(directory) / f"report_{number}.tsv"
            with open(path, "w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\r\n")
                writer.writerow(COLUMNS)
                writer.writerows(lines)
            paths.append(path)
        texts = render(build(paths))
    return tuple(list(csv.reader(io.StringIO(text, newline=""), delimiter="\t")) for text in texts)


@settings(max_examples=300, deadline=None)
@given(runs())
def test_tables_are_those_of_a_plain_reading(run_):
    reports, cells = run_
    precursor_table, protein_table = run(reports)
    precursor_rows, protein_rows = expected_tables(cells)
    replicates = sorted({replicate for values in cells.values() for replicate in values})
    assert precursor_table[0][5:] == replicates
    assert protein_table[0][3:] == replicates
    assert precursor_table[1:] == precursor_rows
    assert protein_table[1:] == protein_rows


@settings(max_examples=200, deadline=None)
@given(runs(), st.randoms())
def test_order_of_lines_and_of_reports_does_not_matter(run_, random):
    reports, _ = run_
    first = run(reports)
    shuffled = [list(lines) for lines in reports]
    for lines in shuffled:
        random.shuffle(lines)
    random.shuffle(shuffled)
    assert run(shuffled) == first


@settings(max_examples=200, deadline=None)
@given(runs())
def test_every_number_reads_back_as_the_number_in_the_report(run_):
    reports, cells = run_
    precursor_table, _ = run(reports)
    header = precursor_table[0]
    for row in precursor_table[1:]:
        values = cells[(row[0], row[1], row[2]), row[3], row[4]]
        for replicate, text in zip(header[5:], row[5:], strict=True):
            area = values.get(replicate)
            assert (text == "") == (area is None)
            if area is not None:
                assert float(text) == area
