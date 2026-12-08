"""Command line of the quantity table writer.

Exit status: 0 the tables were written; 1 a report cannot be turned into tables (the
message says what to fix); 2 the program was called wrongly or failed.
"""

from __future__ import annotations

import argparse
import os
import sys
import traceback
from collections.abc import Iterable

from . import __version__
from .report import ReportError, read_report
from .tables import QuantTables, write_table

EXIT_OK = 0
EXIT_REJECTED = 1
EXIT_FAILED = 2

# The names of the two files. The workflow publishes and uploads them under these names.
PRECURSOR_FILE = "skyline_precursors_unnormalized.tsv"
PROTEIN_FILE = "skyline_proteins_unnormalized.tsv"


class _CallError(Exception):
    """The program cannot do what it was asked; nothing is wrong with the reports."""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="quant-tables",
        description=(
            "Write two tables from the Skyline precursor reports of an nf-skyline-dia-ms "
            f"run: {PRECURSOR_FILE} (one row per protein and precursor) and {PROTEIN_FILE} "
            "(one row per protein), each with one column per replicate. The values are "
            "Skyline's total fragment areas, not normalized."
        ),
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument(
        "--report",
        action="append",
        required=True,
        metavar="FILE",
        help="a Skyline precursor report: tab separated, invariant column names, one "
        "line per precursor and replicate. Give the option once per Skyline document; "
        "all reports go into the same two tables.",
    )
    parser.add_argument(
        "--output-dir",
        default=".",
        help="directory for the two tables (default: the current directory)",
    )
    return parser


def _write(path: str, rows: Iterable[list[str]]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as handle:
        write_table(handle, rows)


def _count(number: int, singular: str, plural: str | None = None) -> str:
    return f"{number:,} {singular if number == 1 else (plural or singular + 's')}"


def _run(args: argparse.Namespace) -> int:
    seen: dict[str, str] = {}
    for path in args.report:
        if not os.path.isfile(path):
            raise _CallError(f"the report {path!r} does not exist or is not a file")
        real = os.path.realpath(path)
        if real in seen:
            raise _CallError(f"the report {path!r} was given twice")
        seen[real] = path

    tables = QuantTables()
    for path in args.report:
        name = os.path.basename(path)
        try:
            tables.add_report(name, read_report(path, name))
        except OSError as error:
            raise _CallError(f"cannot read the report {path!r}: {error}") from error

    precursor_path = os.path.join(args.output_dir, PRECURSOR_FILE)
    protein_path = os.path.join(args.output_dir, PROTEIN_FILE)
    try:
        os.makedirs(args.output_dir, exist_ok=True)
        _write(precursor_path, tables.precursor_table())
        _write(protein_path, tables.protein_table())
    except OSError as error:
        raise _CallError(f"cannot write to {args.output_dir!r}: {error}") from error

    print(
        f"Quantity tables from {_count(len(tables.reports), 'Skyline report')}: "
        f"{_count(len(tables.replicates), 'replicate')}, "
        f"{_count(tables.n_proteins, 'protein')}, "
        f"{_count(tables.n_precursor_rows, 'precursor row')}."
    )
    print(f"Wrote {precursor_path} and {protein_path}")
    if tables.repeated_lines:
        print(
            f"Warning: {_count(tables.repeated_lines, 'line repeats', 'lines repeat')} an "
            "earlier line (same protein, precursor, replicate and area). Each was counted "
            "once.",
            file=sys.stderr,
        )
    if tables.lines_without_replicate:
        print(
            f"Warning: {_count(tables.lines_without_replicate, 'line names', 'lines name')} "
            "no replicate. A precursor with no result in any replicate has a row of empty "
            "cells.",
            file=sys.stderr,
        )
    if not tables.n_precursor_rows:
        print(
            "Warning: the reports hold no precursor. The tables have a header and no rows.",
            file=sys.stderr,
        )
    elif not tables.replicates:
        print(
            "Warning: the reports hold no replicate. The tables have no replicate column.",
            file=sys.stderr,
        )
    return EXIT_OK


def main(argv: list[str] | None = None) -> int:
    # A console that cannot show a character in a name gets an escape, not a crash.
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="backslashreplace")
    args = build_parser().parse_args(argv)
    try:
        return _run(args)
    except ReportError as error:
        print(str(error), file=sys.stderr)
        print(
            "No quantity tables were written. The Skyline document itself is not affected.",
            file=sys.stderr,
        )
        return EXIT_REJECTED
    except _CallError as error:
        print(f"quant-tables: {error}", file=sys.stderr)
        return EXIT_FAILED
    except Exception:
        traceback.print_exc()
        print(
            "quant-tables: internal error. This is a bug in the program, not a problem "
            "with the Skyline reports.",
            file=sys.stderr,
        )
        return EXIT_FAILED


if __name__ == "__main__":
    sys.exit(main())
