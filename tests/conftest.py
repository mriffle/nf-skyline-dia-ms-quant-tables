"""Fixtures for the tests that run the old tool in its container.

The old tool is run on every accepted corpus case in one container, because starting the
container costs more than any one case.
"""

from __future__ import annotations

import os

import pytest
from corpus import ACCEPTED_CASES
from helpers import OLD_IMAGE, docker_available, docker_run, write_old_tool_inputs


def need_docker() -> None:
    if docker_available():
        return
    message = f"needs Docker and the image {OLD_IMAGE}"
    if os.environ.get("REQUIRE_DOCKER"):
        pytest.fail(message)
    pytest.skip(message)


LOOP = r"""
for d in */; do
    d="${d%/}"
    ( cd "$d" && bash command.sh > command.log 2>&1; echo $? > command.exit )
done
"""


def collect(root, names):
    """name -> (exit status, log, directory) of each directory the loop ran in."""
    results = {}
    for name in names:
        directory = root / name
        exit_file = directory / "command.exit"
        status = int(exit_file.read_text().strip()) if exit_file.exists() else None
        log = (directory / "command.log").read_text(encoding="utf-8", errors="replace")
        results[name] = (status, log, directory)
    return results


@pytest.fixture(scope="session")
def old_tool_runs(tmp_path_factory):
    """`dia_qc parse` and `dia_qc db_export` on every accepted case."""
    need_docker()
    root = tmp_path_factory.mktemp("old-tool")
    for case in ACCEPTED_CASES:
        write_old_tool_inputs(
            [data for _, data in case.reports], root / case.name, by_gene=case.by_gene
        )
    done = docker_run(OLD_IMAGE, root, LOOP)
    assert done.returncode == 0, done.stderr
    return collect(root, [case.name for case in ACCEPTED_CASES])
