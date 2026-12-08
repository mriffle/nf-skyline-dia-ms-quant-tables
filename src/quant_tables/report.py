"""Reads a Skyline precursor report: one line per precursor and replicate.

The report is the one Skyline writes with `--report-format=TSV --report-invariant` from a
view on precursors with the results as a sublist. Columns are found by name, so their order
does not matter and a report with more columns (the QC report's, for example) is read too.
"""

from __future__ import annotations

import csv
import math
from collections.abc import Iterator
from typing import NamedTuple

# Skyline's invariant names of the report columns.
PROTEIN_NAME = "ProteinName"
PROTEIN_ACCESSION = "ProteinAccession"
PROTEIN_GENE = "ProteinGene"
MODIFIED_SEQUENCE = "ModifiedSequence"
PRECURSOR_CHARGE = "PrecursorCharge"
REPLICATE_NAME = "ReplicateName"
TOTAL_AREA_FRAGMENT = "TotalAreaFragment"

REQUIRED_COLUMNS = (
    PROTEIN_NAME,
    MODIFIED_SEQUENCE,
    PRECURSOR_CHARGE,
    REPLICATE_NAME,
    TOTAL_AREA_FRAGMENT,
)
# Left empty in the tables when the report does not have them.
OPTIONAL_COLUMNS = (PROTEIN_ACCESSION, PROTEIN_GENE)

# What Skyline writes where it has no value.
MISSING = frozenset({"", "#N/A", "NaN"})

NO_VALUE = math.nan


class ReportError(Exception):
    """A report cannot be turned into tables. The message says where and what to do."""


class Line(NamedTuple):
    number: int  # line of the file, counted from 1 (the header is line 1)
    protein: tuple[str, str, str]  # name, accession, gene
    sequence: str
    charge: str
    replicate: str | None  # None where the precursor has no result in any replicate
    area: float  # NO_VALUE where Skyline has no area


def _columns(header: list[str], name: str) -> dict[str, int]:
    positions: dict[str, int] = {}
    for position, column in enumerate(header):
        if column in positions and column in REQUIRED_COLUMNS + OPTIONAL_COLUMNS:
            raise ReportError(
                f"The Skyline report {name} has two columns named {column!r}. "
                "Each column may be in the report once."
            )
        positions.setdefault(column, position)
    missing = [column for column in REQUIRED_COLUMNS if column not in positions]
    if missing:
        raise ReportError(
            f"The Skyline report {name} has no column named "
            f"{_listed(missing)}. Its columns are: {_listed(header)}. "
            "The report must hold one line per precursor and replicate, and must be "
            "exported with Skyline's invariant column names (--report-invariant), tab "
            "separated."
        )
    return positions


def _listed(names: list[str]) -> str:
    return ", ".join(repr(name) for name in names) if names else "(none)"


def read_report(path: str, name: str) -> Iterator[Line]:
    """The lines of the report at `path`. `name` is what messages call the file."""
    try:
        with open(path, encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration:
                raise ReportError(
                    f"The Skyline report {name} is empty: it has no header line."
                ) from None
            positions = _columns(header, name)
            width = len(header)
            i_name = positions[PROTEIN_NAME]
            i_accession = positions.get(PROTEIN_ACCESSION)
            i_gene = positions.get(PROTEIN_GENE)
            i_sequence = positions[MODIFIED_SEQUENCE]
            i_charge = positions[PRECURSOR_CHARGE]
            i_replicate = positions[REPLICATE_NAME]
            i_area = positions[TOTAL_AREA_FRAGMENT]

            for row in reader:
                if not row:
                    continue
                if len(row) != width:
                    raise ReportError(
                        f"Line {reader.line_num} of the Skyline report {name} has "
                        f"{len(row)} fields; the header has {width}. The file is damaged "
                        "or is not a tab-separated Skyline report."
                    )
                text = row[i_area]
                if text in MISSING:
                    area = NO_VALUE
                else:
                    try:
                        area = float(text)
                    except ValueError:
                        area = math.inf
                    if not math.isfinite(area):
                        raise ReportError(
                            f"Line {reader.line_num} of the Skyline report {name}: the "
                            f"{TOTAL_AREA_FRAGMENT} value {text!r} is not a number."
                        )
                replicate = row[i_replicate]
                yield Line(
                    reader.line_num,
                    (
                        row[i_name],
                        row[i_accession] if i_accession is not None else "",
                        row[i_gene] if i_gene is not None else "",
                    ),
                    row[i_sequence],
                    row[i_charge],
                    None if replicate in MISSING else replicate,
                    area,
                )
    except UnicodeDecodeError as error:
        raise ReportError(
            f"The Skyline report {name} is not UTF-8 text (byte {error.start}). "
            "It must be the tab-separated report that Skyline exports."
        ) from error
    except csv.Error as error:
        raise ReportError(
            f"The Skyline report {name} cannot be read as tab-separated text: {error}."
        ) from error
