"""The built image: the program as the workflow will run it.

Set QUANT_TABLES_IMAGE to the image to test, for example

    docker build -t quant-tables:dev .
    QUANT_TABLES_IMAGE=quant-tables:dev pytest -m image
"""

from __future__ import annotations

import os
import shlex
import subprocess

import pytest
from corpus import CASES
from helpers import docker_run, read_outputs, tool_args, write_reports

from quant_tables import __version__

pytestmark = pytest.mark.image

IMAGE = os.environ.get("QUANT_TABLES_IMAGE")


@pytest.fixture(scope="session")
def image():
    if IMAGE:
        return IMAGE
    message = "set QUANT_TABLES_IMAGE to the image to test"
    if os.environ.get("REQUIRE_IMAGE"):
        pytest.fail(message)
    pytest.skip(message)


def in_image(image, *command, user=None):
    args = ["docker", "run", "--rm"]
    if user:
        args += ["-u", user]
    return subprocess.run([*args, image, *command], capture_output=True, text=True, timeout=300)


def test_version_is_the_package_version(image):
    """Run through the entrypoint, with no shell: the way `docker run IMAGE COMMAND` does."""
    done = in_image(image, "quant-tables", "--version")
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == f"quant-tables {__version__}"


def test_what_nextflow_needs_is_there(image):
    """Nextflow runs a task script with bash and measures the task with ps."""
    done = in_image(image, "bash", "-c", "ps -o pid= -p $$ && command -v quant-tables")
    assert done.returncode == 0, done.stderr


def test_runs_as_a_user_the_image_has_never_heard_of(image):
    """Nextflow runs the container as the launching user, who has no account inside it."""
    script = (
        "cd /tmp && "
        "printf 'ProteinName\\tModifiedSequence\\tPrecursorCharge\\tReplicateName\\t"
        "TotalAreaFragment\\r\\nP1\\tAAK\\t2\\trep1\\t3\\r\\n' > r.tsv && "
        "quant-tables --report r.tsv --output-dir out && "
        "cat out/skyline_proteins_unnormalized.tsv"
    )
    done = in_image(image, "bash", "-c", script, user="12345:54321")
    assert done.returncode == 0, done.stderr
    assert done.stdout.endswith("ProteinName\tProteinAccession\tProteinGene\trep1\nP1\t\t\t3\n")


@pytest.fixture(scope="session")
def corpus_in_image(image, tmp_path_factory):
    """Every corpus case run by the image, in one container."""
    root = tmp_path_factory.mktemp("image")
    for case in CASES:
        write_reports(case, root / case.name)
        command = shlex.join(["quant-tables", *tool_args(case)])
        (root / case.name / "command.sh").write_text(command + "\n", encoding="utf-8")
    loop = (
        'for d in */; do d="${d%/}"; '
        '( cd "$d" && bash command.sh > command.log 2>&1; echo $? > command.exit ); done'
    )
    done = docker_run(image, root, loop)
    assert done.returncode == 0, done.stderr
    return root


@pytest.mark.parametrize("case", CASES, ids=lambda case: case.name)
def test_corpus_case_in_the_image(case, corpus_in_image):
    directory = corpus_in_image / case.name
    log = (directory / "command.log").read_text(encoding="utf-8", errors="replace")
    assert int((directory / "command.exit").read_text()) == (0 if case.accepted else 1), log
    assert "Traceback" not in log
    if case.accepted:
        assert read_outputs(directory / "tables") == (case.precursors, case.proteins)
    else:
        assert not (directory / "tables").exists()
