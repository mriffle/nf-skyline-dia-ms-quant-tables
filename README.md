# nf-skyline-dia-ms-quant-tables

Writes the precursor and protein quantity tables of the
[nf-skyline-dia-ms](https://github.com/mriffle/nf-skyline-dia-ms) workflow from the Skyline
documents of a run.

The workflow exports one report per Skyline document and runs this program once on all of
them. The result is two tab-separated files, with one column per replicate of the run:

| File | One row per | Cell |
|---|---|---|
| `skyline_precursors_unnormalized.tsv` | protein and precursor (modified sequence and charge) | Skyline's total fragment area of the precursor in the replicate |
| `skyline_proteins_unnormalized.tsv` | protein | the sum of the areas of the protein's precursors in the replicate |

The values are not normalized, not imputed and not filtered. They are the numbers in the
Skyline document.

The file names start with `skyline_` because the quantities are Skyline's. Tables of the
same kind from another program, should the workflow write them, would stand beside these
under their own prefix.

It is a Python package with no dependencies, published as the container image
`quay.io/protio/nf-skyline-dia-ms-quant-tables`.

## The tables

```
ProteinName                ProteinAccession  ProteinGene  ModifiedSequence  PrecursorCharge  rep1      rep2
sp|P02768|ALBU_HUMAN       P02768            ALB          LVNEVTEFAK        2                18794714  4922394
sp|P02768|ALBU_HUMAN       P02768            ALB          LVNEVTEFAK        3                492343.1875
```

- **Columns.** `ProteinName`, `ProteinAccession` and `ProteinGene` come first in both
  files; the precursor file then has `ModifiedSequence` and `PrecursorCharge`. They are
  Skyline's names for the same things. Then one column per replicate, named after the
  replicate, in plain text order (`rep10` before `rep2`).
- **Rows.** In the order of protein name, accession, gene, modified sequence and charge
  (charge as a number). The order does not depend on the order of the reports or of
  their lines.
- **A protein is what Skyline calls a protein.** In a document grouped by gene or with
  protein groups, a row is the group: its name lists the members, and the gene is in its
  own column. This program does no grouping of its own.
- **A precursor that Skyline lists under several proteins** has a row under each of them
  and counts in the sum of each.
- **Empty cell.** Skyline has no area for the precursor in the replicate (`#N/A` in the
  report), or, in a run with batches, the document of the replicate's batch does not have
  the precursor. A protein cell is empty when none of the protein's precursors has an
  area in the replicate. An area of zero is written as `0`.
- **Numbers** are written as the shortest text that reads back as the same number. Nothing
  is rounded. Whole numbers have no decimal point.
- **Runs with batches** have one Skyline document per batch. All of them go into the same
  two tables, so a replicate name may be used once in a run.
- The files are UTF-8, lines end in LF, and a field is quoted only when it holds a tab, a
  quote or a line break.

## Command line

```bash
quant-tables --report final.report.tsv --output-dir quant_tables
quant-tables --report batchA_final.report.tsv --report batchB_final.report.tsv --output-dir quant_tables
```

| Option | |
|---|---|
| `--report FILE` | A Skyline precursor report. Give it once per Skyline document. |
| `--output-dir DIR` | Where the two files go. Default: the current directory. |
| `--version` | |

| Exit status | Meaning |
|---|---|
| 0 | The tables were written. Warnings, if any, are on stderr. |
| 1 | A report cannot be turned into tables. The message says where and what to do. Nothing was written. |
| 2 | The program was called wrongly, a file could not be read or written, or it failed. |

### The report it reads

A tab-separated Skyline report with invariant column names (`--report-format=TSV
--report-invariant`), one line per precursor and replicate. Columns are found by name, in
any order, and other columns are ignored.

| Column | |
|---|---|
| `ProteinName`, `ModifiedSequence`, `PrecursorCharge`, `ReplicateName`, `TotalAreaFragment` | required |
| `ProteinAccession`, `ProteinGene` | optional; the table columns are empty without them |

The workflow's report definition for it is in the script of `SKYLINE_EXPORT_QUANT_REPORT`
(`modules/quant_tables.nf` in the workflow repository).

### What stops it (exit status 1)

| Problem | Why it cannot go on |
|---|---|
| A required column is missing, or is there twice | Not the report this program reads: exported without invariant names, comma separated, or another report. |
| The file is empty or is not UTF-8 text | |
| A line has another number of fields than the header | The file is damaged. |
| A `TotalAreaFragment` value is neither a number nor `#N/A` | |
| Two lines give different areas for the same protein, precursor and replicate | There is no one value to write. Happens when a peptide is in a protein twice and a peak was edited by hand at one place. |
| A replicate is in two reports | One table holds every replicate; the two could not be told apart. |
| A replicate is named like a column heading (`ProteinName`, ...) | |

### What it warns about (exit status 0)

- Lines that repeat an earlier line: the same protein, precursor, replicate and area. Each
  is counted once.
- Lines that name no replicate (a document without results). The precursor has a row of
  empty cells.
- No precursor at all, or no replicate at all. The tables have a header and no rows, or no
  replicate column.

## Where the values come from

The tables hold the values that the workflow's `qc_report.export_tables` writes to
`precursors_wide_unnormalized.tsv` and `proteins_wide_unnormalized.tsv` with
`dia_qc parse` and `dia_qc db_export` (image `quay.io/mauraisa/dia_qc_report:2.7.0`), when
neither imputation nor a replicate filter is on. The differential tests hold this program
to that on every case of the corpus, and `tests/test_real.py` on real reports. The layout
is different: the accession and gene columns are new, and the columns have Skyline's names.

The values differ in these cases, each one a case in `tests/corpus.py` with its reason:

| Case | The old tool | This program |
|---|---|---|
| A report lists a precursor twice under one protein, with the same area | adds the area to the protein twice | counts the precursor once |
| The same precursor has different areas under two proteins | stops | each row has the area of its own protein |
| Two proteins have the same name and different accessions | one row | two rows |
| The report has no accession column | crashes | writes the tables with the column empty |
| A precursor has no result in any replicate (no chromatogram) | leaves the precursor out, and a protein that has only such precursors | a row of empty cells |
| The document has no results | stops | writes the rows with no replicate column |

The first and the third case are seen in practice. `tests/test_real.py` allows exactly
those two on real reports. Before workflow commit `d82b835` (audit item
R74) a document made with the default settings listed a peptide that occurs twice in a
protein once per occurrence, and the old tool's protein totals counted it twice. A
precursor has no chromatogram when the library holds precursors that no MS file of the run
covers.

## Size and speed

One number of 8 bytes is kept per table row and replicate, whatever the size of the
reports: 200,000 rows and 1,000 replicates need about 1.6 GB. A report of 1.67 million
lines (406 MB, 24 replicates) takes 4 seconds and 65 MB.

## Development

```bash
python -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/ruff check . && .venv/bin/ruff format --check .
.venv/bin/pytest -m "not docker and not image and not real"     # seconds
docker build -t quant-tables:dev .
QUANT_TABLES_IMAGE=quant-tables:dev .venv/bin/pytest -m "not real"   # everything in CI, ~1 min
```

| Tests | What they check | Needs |
|---|---|---|
| `test_cases.py` | every case of `corpus.py` through the library and the command line | |
| `test_properties.py` | generated runs: the tables are those of a plain reading, whatever the order of lines and reports; numbers read back unchanged | |
| `test_cli.py`, `test_units.py` | wrong calls, console text, number formatting, version | |
| `test_skyline_export.py` | a report that SkylineCmd wrote in a real run with the workflow's template | |
| `test_differential.py` | the corpus against `dia_qc parse` and `dia_qc db_export` | Docker, the `dia_qc_report` image |
| `test_image.py` | the built image: the corpus, an unknown user, what Nextflow needs | `QUANT_TABLES_IMAGE` |
| `test_real.py` | real Skyline reports against the old tool; not in CI | `QUANT_TABLES_REAL_REPORTS`, Docker |

## Releasing

1. Set the version in `pyproject.toml` and `src/quant_tables/__init__.py`.
2. Publish a GitHub release with the tag `v<version>`. The release workflow builds the
   image, runs every test against it, and pushes `quay.io/protio/nf-skyline-dia-ms-quant-tables:<version>`.
   It needs the repository secrets `QUAY_USERNAME` and `QUAY_PASSWORD`.
3. Point `quant_tables` in the workflow's `container_images.config` at the new tag.

Nothing reaches users before step 3.
