# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is

The quantity table writer of the `nf-skyline-dia-ms` workflow: a dependency-free Python
package, published as a container image, that the workflow runs once near the end of every
run that makes a Skyline document (process `WRITE_QUANT_TABLES`). It reads one Skyline
precursor report per document and writes `skyline_precursors_unnormalized.tsv` and
`skyline_proteins_unnormalized.tsv`, each with one column per replicate. `README.md` is the
reference for its behaviour; read it first.

It sits in an umbrella directory beside the workflow (`../nf-skyline-dia-ms`), its config
GUI (`../nf-skyline-dia-ms-config-gui`) and its metadata validator
(`../nf-skyline-dia-ms-metadata-validate`). Each is its own git repository.

It is also the first piece of the replacement of the `dia_qc` image (see the umbrella
`CLAUDE.md`). Its values are those of `dia_qc parse` and `dia_qc db_export`; the listed
differences are deliberate.

## The contract with the workflow

The workflow depends on exactly these things. Changing any of them is a two-repository
change (the process is in the workflow's `modules/quant_tables.nf`):

- the command line: `--report` (repeatable) and `--output-dir`;
- the exit status: 0 written, 1 a report cannot be used, 2 the call failed;
- the names of the two files;
- the columns of the report: the report definition that the workflow's
  `SKYLINE_EXPORT_QUANT_REPORT` writes (`modules/quant_tables.nf`) must export what
  `src/quant_tables/report.py` requires, under Skyline's invariant names.

The two files are also what users read and what is uploaded to PanoramaWeb. Their names,
their column headings, the order of rows and columns and the way numbers are written are
a format that people will have scripts for. Change them only with a reason, and say so in
the release notes.

The workflow pins an image tag. Nothing here reaches users until a release is published
and the workflow's `container_images.config` is pointed at the new tag.

## Layout

```
src/quant_tables/
  report.py    a report file -> lines (protein, precursor, replicate, area); stop errors
  tables.py    lines of all reports -> the two tables; stop errors across lines
  cli.py       arguments, files, console text, exit status
tests/
  corpus.py    every behaviour as a case: reports, and the tables or the stop error
  ...          see the table in README.md
```

## Rules

- **No runtime dependencies.** The standard library only. Development tools go in the
  `dev` extra.
- **The corpus comes first.** A change in behaviour starts with a case in
  `tests/corpus.py`. If the tables then differ from the old tool's, the case's
  `difference` says why; the differential test fails on a difference nobody listed, and on
  a listed one that is no longer there. Do not guess what the old tool does: the first
  three guesses made here were wrong. Run it.
- **A value is never changed and never invented.** No rounding, no normalization, no
  imputation, no filter. Where there is no one value for a cell, the program stops.
- **The step runs at the end of a run that may have taken days.** A stop error is for
  input that would give a wrong table. For anything else, write the tables and warn.
- **Nothing is written unless everything is.** All reports are read before the first file
  is opened.
- **Memory does not grow with the reports**, only with the tables (see `tables.py`). Do
  not keep lines or texts.
- Messages are for a scientist reading a Nextflow error: no jargon from this code base,
  and a way out.

## Commands

```bash
.venv/bin/ruff check . && .venv/bin/ruff format --check .
.venv/bin/pytest -m "not docker and not image and not real"            # seconds
docker build -t quant-tables:dev .
QUANT_TABLES_IMAGE=quant-tables:dev .venv/bin/pytest -m "not real"     # what CI runs, ~1 min
QUANT_TABLES_REAL_REPORTS=~/nf-skyline-dia-ms-test/out .venv/bin/pytest -m real   # ~10 min
```

The last one compares with the old tool on every distinct real report in the workflow's
test cache. Run it before a release that touches how values are read or summed.

## Releasing

See "Releasing" in README.md. The version is in two places (`pyproject.toml` and
`src/quant_tables/__init__.py`); a unit test and the release workflow both check that they
agree, and the release workflow checks the tag against them.
