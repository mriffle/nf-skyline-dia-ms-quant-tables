"""Collects the lines of one or more Skyline reports and lays them out as two tables.

Precursor table: one row per protein and precursor (modified sequence and charge), one
column per replicate, the cell is Skyline's total fragment area. A precursor that Skyline
lists under several proteins has a row under each.

Protein table: one row per protein, one column per replicate, the cell is the sum of the
areas of the protein's precursor rows in that replicate, or empty when none has an area.

Memory: one 8-byte number per row and replicate, so a table of 200,000 rows and 1,000
replicates needs about 1.6 GB, whatever the size of the reports.
"""

from __future__ import annotations

import csv
import math
from array import array
from collections.abc import Iterable, Iterator
from typing import TextIO

from .report import (
    MODIFIED_SEQUENCE,
    PRECURSOR_CHARGE,
    PROTEIN_ACCESSION,
    PROTEIN_GENE,
    PROTEIN_NAME,
    Line,
    ReportError,
)

PROTEIN_HEADER = (PROTEIN_NAME, PROTEIN_ACCESSION, PROTEIN_GENE)
PRECURSOR_HEADER = (*PROTEIN_HEADER, MODIFIED_SEQUENCE, PRECURSOR_CHARGE)

_NAN = math.nan


def format_number(value: float) -> str:
    """The shortest text that reads back as the same number; no exponent for whole numbers."""
    if value.is_integer() and abs(value) < 1e16:
        return str(int(value))
    return repr(value)


def write_table(handle: TextIO, rows: Iterable[list[str]]) -> None:
    """Tab separated, one line per row, a field quoted only where it has to be."""
    csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def _charge_order(charge: str) -> tuple[int, int, str]:
    """Charges in numeric order (2, 3, 10); anything that is not a whole number after them."""
    if charge.isascii() and charge.isdigit():
        return (0, int(charge), "")
    return (1, 0, charge)


class QuantTables:
    def __init__(self) -> None:
        self._proteins: dict[tuple[str, str, str], int] = {}
        # (protein number, modified sequence, charge) -> row number
        self._rows: dict[tuple[int, str, str], int] = {}
        self._replicates: dict[str, int] = {}
        self._replicate_report: list[int] = []  # index into self.reports
        # Per replicate: the area of each row (NaN where there is none), and whether a
        # line for that row has been read. Both grow as rows are met.
        self._areas: list[array] = []
        self._read: list[bytearray] = []
        self.reports: list[str] = []
        self.repeated_lines = 0
        self.lines_without_replicate = 0

    # -- reading ---------------------------------------------------------------------

    def add_report(self, name: str, lines: Iterable[Line]) -> None:
        """Add the lines of one report. `name` is what messages call the report."""
        report = len(self.reports)
        self.reports.append(name)
        proteins = self._proteins
        rows = self._rows
        replicates = self._replicates
        last_protein_key = None
        protein = -1
        for line in lines:
            if line.protein != last_protein_key:
                last_protein_key = line.protein
                protein = proteins.setdefault(line.protein, len(proteins))
            row = rows.setdefault((protein, line.sequence, line.charge), len(rows))

            if line.replicate is None:
                # A precursor with no result in any replicate: it gets a row of empty cells.
                self.lines_without_replicate += 1
                continue

            column = replicates.get(line.replicate)
            if column is None:
                column = self._new_replicate(line.replicate, report)
            elif self._replicate_report[column] != report:
                raise ReportError(
                    f"The replicate {line.replicate!r} is in two Skyline reports: "
                    f"{self.reports[self._replicate_report[column]]} and {name}. One table "
                    "holds every "
                    "replicate of the run, so a replicate name may be used once in a run. "
                    "Rename the MS files of one of the batches."
                )

            areas = self._areas[column]
            read = self._read[column]
            if row >= len(areas):
                grow = row + 1 - len(areas)
                areas.extend(array("d", (_NAN,)) * grow)
                read.extend(bytes(grow))
            if read[row]:
                earlier = areas[row]
                same = earlier == line.area or (earlier != earlier and line.area != line.area)
                if not same:
                    raise ReportError(
                        f"Line {line.number} of the Skyline report {name}: the precursor "
                        f"{line.sequence} (charge {line.charge}) of the protein "
                        f"{line.protein[0]!r} has the area {_shown(line.area)} in the "
                        f"replicate {line.replicate!r}, and an earlier line gives it "
                        f"{_shown(earlier)}. The report lists this precursor twice under "
                        "one protein with different areas, so there is no one value to "
                        "write. Remove the repeated peptide from the protein in the "
                        "Skyline document, or make its two peaks the same."
                    )
                self.repeated_lines += 1
                continue
            read[row] = 1
            areas[row] = line.area

    def _new_replicate(self, replicate: str, report: int) -> int:
        if replicate in PRECURSOR_HEADER:
            raise ReportError(
                f"A replicate is named {replicate!r}, which is the heading of a column of "
                "the tables. Rename the MS file."
            )
        column = len(self._replicates)
        self._replicates[replicate] = column
        self._replicate_report.append(report)
        self._areas.append(array("d"))
        self._read.append(bytearray())
        return column

    # -- the tables ------------------------------------------------------------------

    @property
    def replicates(self) -> list[str]:
        """Replicate names in the order of the table columns."""
        return sorted(self._replicates)

    @property
    def n_proteins(self) -> int:
        return len(self._proteins)

    @property
    def n_precursor_rows(self) -> int:
        return len(self._rows)

    def _columns(self) -> list[array]:
        return [self._areas[self._replicates[name]] for name in self.replicates]

    def precursor_table(self) -> Iterator[list[str]]:
        """Header, then the rows in the order of protein, modified sequence and charge."""
        yield [*PRECURSOR_HEADER, *self.replicates]
        proteins = sorted(self._proteins, key=self._proteins.__getitem__)
        columns = self._columns()
        ordered = sorted(
            self._rows.items(),
            key=lambda item: (proteins[item[0][0]], item[0][1], _charge_order(item[0][2])),
        )
        for (protein, sequence, charge), row in ordered:
            cells = [*proteins[protein], sequence, charge]
            for areas in columns:
                value = areas[row] if row < len(areas) else _NAN
                cells.append("" if value != value else format_number(value))
            yield cells

    def protein_table(self) -> Iterator[list[str]]:
        """Header, then one row per protein in the order of name, accession and gene."""
        yield [*PROTEIN_HEADER, *self.replicates]
        members: list[list[int]] = [[] for _ in self._proteins]
        for (protein, _sequence, _charge), row in self._rows.items():
            members[protein].append(row)
        columns = self._columns()
        for key in sorted(self._proteins):
            rows = members[self._proteins[key]]
            cells = list(key)
            for areas in columns:
                size = len(areas)
                values = [areas[row] for row in rows if row < size]
                values = [value for value in values if value == value]
                cells.append(format_number(math.fsum(values)) if values else "")
            yield cells


def _shown(value: float) -> str:
    return "(none)" if value != value else format_number(value)
