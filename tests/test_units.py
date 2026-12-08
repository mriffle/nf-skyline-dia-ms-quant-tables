"""Small pieces: number formatting, and that the version is the same wherever it is written."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from quant_tables import __version__
from quant_tables.tables import format_number

ROOT = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize(
    ("value", "text"),
    [
        (0.0, "0"),
        (-0.0, "0"),
        (18794714.0, "18794714"),
        (492343.1875, "492343.1875"),
        (0.1, "0.1"),
        (1.5e7, "15000000"),
        (9007199254740992.0, "9007199254740992"),
        (1e16, "1e+16"),
        (1.25e-7, "1.25e-07"),
    ],
)
def test_format_number(value, text):
    assert format_number(value) == text
    assert float(text) == value


def test_version_in_pyproject_is_the_package_version():
    declared = re.search(r'^version = "([^"]+)"', (ROOT / "pyproject.toml").read_text(), re.M)
    assert declared and declared.group(1) == __version__


def test_no_runtime_dependencies():
    assert re.search(r"^dependencies = \[\]$", (ROOT / "pyproject.toml").read_text(), re.M)
