"""Shared by the tests: turning a corpus case into library calls, command lines and files,
and comparing this program's tables with those of the tool they come from."""

from __future__ import annotations

import csv
import io
import math
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from corpus import Case

from quant_tables.cli import PRECURSOR_FILE, PROTEIN_FILE
from quant_tables.report import read_report
from quant_tables.tables import QuantTables, write_table

# The image of the tool whose unnormalized tables this program reproduces.
OLD_IMAGE = os.environ.get("DIA_QC_IMAGE", "quay.io/mauraisa/dia_qc_report:2.7.0")

OLD_PRECURSOR_FILE = "precursors_wide_unnormalized.tsv"
OLD_PROTEIN_FILE = "proteins_wide_unnormalized.tsv"

# Columns that `dia_qc parse` needs in a precursor report and this program does not read.
# The old tool gets them with a constant value in every line.
OLD_TOOL_COLUMNS = {
    "PrecursorMz": "500.5",
    "AverageMassErrorPPM": "1.5",
    "TotalAreaMs1": "1000",
    "BestRetentionTime": "10.5",
    "MinStartTime": "10.25",
    "MaxEndTime": "10.75",
    "UserSetTotal": "FALSE",
    "MaxFwhm": "0.125",
    "LibraryDotProduct": "0.5",
    "IsotopeDotProduct": "0.5",
}


# -- this program ----------------------------------------------------------------------


def write_reports(case: Case, directory: Path) -> list[Path]:
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, data in case.reports:
        path = directory / name
        path.write_bytes(data)
        paths.append(path)
    return paths


def build(paths: list[Path]) -> QuantTables:
    tables = QuantTables()
    for path in paths:
        tables.add_report(path.name, read_report(str(path), path.name))
    return tables


def render(tables: QuantTables) -> tuple[str, str]:
    """The two files as text: precursors, proteins."""
    texts = []
    for rows in (tables.precursor_table(), tables.protein_table()):
        handle = io.StringIO(newline="")
        write_table(handle, rows)
        texts.append(handle.getvalue())
    return texts[0], texts[1]


def run_library(case: Case, directory: Path) -> tuple[str, str]:
    return render(build(write_reports(case, directory)))


def tool_args(case: Case, output_dir: str = "tables") -> list[str]:
    """Arguments of this program for a case whose reports are in the current directory."""
    args = []
    for name, _ in case.reports:
        args += ["--report", name]
    return [*args, "--output-dir", output_dir]


def run_command_line(case: Case, directory: Path) -> subprocess.CompletedProcess:
    write_reports(case, directory)
    return subprocess.run(
        [sys.executable, "-m", "quant_tables", *tool_args(case)],
        cwd=directory,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=60,
    )


def read_outputs(directory: Path) -> tuple[str, str]:
    return (
        (directory / PRECURSOR_FILE).read_bytes().decode("utf-8"),
        (directory / PROTEIN_FILE).read_bytes().decode("utf-8"),
    )


# -- the old tool ----------------------------------------------------------------------


def old_tool_report(data: bytes) -> bytes:
    """The report with the columns the old tool needs added at the end of every line."""
    newline = b"\r\n" if b"\r\n" in data else b"\n"
    lines = data.split(newline)
    if lines and lines[-1] == b"":
        lines.pop()
    if not lines:
        return data
    header = lines[0].decode("utf-8-sig").split("\t")
    added = [(name, value) for name, value in OLD_TOOL_COLUMNS.items() if name not in header]
    out = [lines[0] + b"".join(b"\t" + name.encode() for name, _ in added)]
    out += [line + b"".join(b"\t" + value.encode() for _, value in added) for line in lines[1:]]
    return newline.join(out) + newline


def replicates_of(data: bytes) -> list[str]:
    rows = list(csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t"))
    if not rows or "ReplicateName" not in rows[0]:
        return []
    position = rows[0].index("ReplicateName")
    names = {row[position] for row in rows[1:] if len(row) > position}
    return sorted(names - {"", "#N/A"})


def old_tool_replicate_report(data: bytes) -> bytes:
    handle = io.StringIO(newline="")
    writer = csv.writer(handle, delimiter="\t", lineterminator="\r\n")
    writer.writerow(["Replicate", "AcquiredTime", "TicArea"])
    for minute, name in enumerate(replicates_of(data)):
        writer.writerow([name, f"01/01/2024 10:{minute % 60:02d}:00", "1000000"])
    return handle.getvalue().encode("utf-8")


def write_old_tool_inputs(reports: list[bytes], directory: Path, by_gene: bool = False) -> None:
    """Reports and a `command.sh` that builds the old tool's database and exports from it."""
    directory.mkdir(parents=True, exist_ok=True)
    commands = ["set -e"]
    for number, data in enumerate(reports):
        (directory / f"precursor_{number}.tsv").write_bytes(old_tool_report(data))
        (directory / f"replicate_{number}.tsv").write_bytes(old_tool_replicate_report(data))
        commands.append(
            shlex.join(
                [
                    "dia_qc",
                    "parse",
                    "--ofname",
                    "qc.db3",
                    "--overwriteMode=append",
                    f"--projectName=project_{number}",
                    *(["--groupBy=gene"] if by_gene else []),
                    f"replicate_{number}.tsv",
                    f"precursor_{number}.tsv",
                ]
            )
        )
    commands.append("dia_qc db_export --precursorTables=10 --proteinTables=10 qc.db3")
    (directory / "command.sh").write_text("\n".join(commands) + "\n", encoding="utf-8")


def docker_available() -> bool:
    if shutil.which("docker") is None:
        return False
    try:
        return (
            subprocess.run(
                ["docker", "image", "inspect", OLD_IMAGE], capture_output=True, timeout=60
            ).returncode
            == 0
        )
    except (OSError, subprocess.TimeoutExpired):
        return False


def docker_run(
    image: str, mount: Path, script: str, timeout: int = 3600
) -> subprocess.CompletedProcess:
    """Run a bash script in a container with `mount` at /work, as the current user."""
    return subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "-u",
            f"{os.getuid()}:{os.getgid()}",
            "-e",
            "HOME=/tmp",
            "-v",
            f"{mount}:/work",
            "-w",
            "/work",
            image,
            "bash",
            "-c",
            script,
        ],
        capture_output=True,
        text=True,
        timeout=timeout,
    )


# -- comparing tables ------------------------------------------------------------------

Cells = dict[tuple[str, ...], dict[str, float | None]]


def _cells(text: str, key_columns: tuple[int, ...], first_replicate: int) -> Cells:
    rows = list(csv.reader(io.StringIO(text, newline=""), delimiter="\t"))
    header = rows[0]
    cells: Cells = {}
    for row in rows[1:]:
        key = tuple(row[i] for i in key_columns)
        assert key not in cells, f"two rows for {key}"
        cells[key] = {
            header[i]: (float(value) if value != "" else None)
            for i, value in enumerate(row)
            if i >= first_replicate
        }
    return cells


def new_cells(precursors: str, proteins: str, by_gene: bool = False) -> tuple[Cells, Cells]:
    """This program's tables, keyed the way the old tool keys its own: by the protein name,
    or by the gene where there is one when the old tool groups by gene."""

    def old_key(name: str, gene: str) -> str:
        return gene if by_gene and gene else name

    def rekey(cells: Cells) -> Cells:
        out: Cells = {}
        for (name, _accession, gene, *rest), values in cells.items():
            key = (old_key(name, gene), *rest)
            assert key not in out, f"two rows of this program map to the old tool's row {key}"
            out[key] = values
        return out

    return (
        rekey(_cells(precursors, (0, 1, 2, 3, 4), 5)),
        rekey(_cells(proteins, (0, 1, 2), 3)),
    )


def old_cells(precursors: str, proteins: str) -> tuple[Cells, Cells]:
    return _cells(precursors, (0, 1, 2), 3), _cells(proteins, (0,), 1)


def differences(new: Cells, old: Cells, limit: int = 5) -> list[str]:
    """What differs between two tables, in words; empty when they hold the same values."""
    found = []
    for key in sorted(set(new) - set(old)):
        found.append(f"row {key} is only in this program's table")
    for key in sorted(set(old) - set(new)):
        found.append(f"row {key} is only in the old tool's table")
    for key in sorted(set(new) & set(old)):
        ours, theirs = new[key], old[key]
        if set(ours) != set(theirs):
            found.append(f"row {key}: replicates {sorted(ours)} against {sorted(theirs)}")
            continue
        for replicate, value in ours.items():
            other = theirs[replicate]
            same = (value is None and other is None) or (
                (value is not None and other is not None)
                and math.isclose(value, other, rel_tol=1e-12, abs_tol=0.0)
            )
            if not same:
                found.append(f"row {key}, replicate {replicate!r}: {value} against {other}")
    if len(found) > limit:
        found = [*found[:limit], f"... and {len(found) - limit} more"]
    return found
