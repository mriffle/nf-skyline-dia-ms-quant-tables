"""Every behaviour of the program as a case: the reports, and the tables or the stop error.

A change in behaviour starts here. The tests run each case through the library, the command
line, the built image, and (for the cases that give tables) the tool whose tables this
program reproduces, `dia_qc parse` followed by `dia_qc db_export`.

`difference` records where the old tool's tables are not the same as this program's, and
why. The differential test fails on a difference nobody listed, and on a listed one that
is no longer there.
"""

from __future__ import annotations

from dataclasses import dataclass

COLUMNS = (
    "ProteinName",
    "ProteinAccession",
    "ProteinGene",
    "ModifiedSequence",
    "PrecursorCharge",
    "ReplicateName",
    "TotalAreaFragment",
)


def report(*rows: tuple[str, ...], columns: tuple[str, ...] = COLUMNS, newline: str = "\r\n"):
    """A report as Skyline writes it: a header and tab-separated lines ending in CR LF."""
    lines = ["\t".join(columns), *("\t".join(row) for row in rows)]
    return (newline.join(lines) + newline).encode("utf-8")


def table(*rows: str) -> str:
    """A table as this program writes it. In a row, ` | ` stands for the tab and `-` for
    an empty cell."""
    return "".join(
        "\t".join("" if cell == "-" else cell for cell in row.split(" | ")) + "\n" for row in rows
    )


@dataclass(frozen=True)
class Case:
    name: str
    reports: tuple[tuple[str, bytes], ...]  # file name and content, in command-line order
    # Accepted cases: the two files, byte for byte.
    precursors: str | None = None
    proteins: str | None = None
    # Rejected cases: fragments that the stop message must contain.
    error: tuple[str, ...] = ()
    # Fragments that the warnings on stderr must contain (accepted cases).
    warnings: tuple[str, ...] = ()
    # Why the old tool's tables differ from these, or None when the values are the same.
    difference: str | None = None
    # The workflow's skyline.group_by_gene: the old tool is then run with --groupBy=gene.
    # This program has no such option; the document is already grouped.
    by_gene: bool = False

    @property
    def accepted(self) -> bool:
        return not self.error


P1 = ("sp|P1|ONE_HUMAN", "P1", "GENE1")
P2 = ("sp|P2|TWO_HUMAN", "P2", "GENE2")
P_HEAD = "ProteinName | ProteinAccession | ProteinGene | ModifiedSequence | PrecursorCharge"
Q_HEAD = "ProteinName | ProteinAccession | ProteinGene"


ACCEPTED_CASES = (
    Case(
        name="one-precursor",
        reports=(("final.report.tsv", report((*P1, "PEPTIDEK", "2", "rep1", "1000"))),),
        precursors=table(
            f"{P_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | PEPTIDEK | 2 | 1000",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 1000",
        ),
    ),
    Case(
        # Columns are in plain text order (rep10 before rep2), rows by protein, sequence
        # and then charge as a number (2, 3, 10). The lines of the report are in no order.
        name="order-of-rows-and-columns",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P2, "ZZK", "2", "rep2", "8"),
                    (*P1, "BBK", "10", "rep2", "6"),
                    (*P1, "BBK", "3", "rep10", "3"),
                    (*P1, "AAK", "2", "rep2", "2"),
                    (*P1, "BBK", "2", "rep2", "4"),
                    (*P1, "BBK", "10", "rep10", "5"),
                    (*P1, "BBK", "3", "rep2", "30"),
                    (*P2, "ZZK", "2", "rep10", "7"),
                    (*P1, "AAK", "2", "rep10", "1"),
                    (*P1, "BBK", "2", "rep10", "40"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep10 | rep2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 1 | 2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 2 | 40 | 4",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 3 | 3 | 30",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 10 | 5 | 6",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | ZZK | 2 | 7 | 8",
        ),
        proteins=table(
            f"{Q_HEAD} | rep10 | rep2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 49 | 42",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | 7 | 8",
        ),
    ),
    Case(
        # Skyline writes #N/A where a precursor has no peak in a replicate. The cell is
        # empty; the protein is the sum of what is there, and empty when nothing is.
        name="missing-areas",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "100"),
                    (*P1, "AAK", "2", "rep2", "#N/A"),
                    (*P1, "BBK", "2", "rep1", "#N/A"),
                    (*P1, "BBK", "2", "rep2", "#N/A"),
                    (*P2, "CCK", "2", "rep1", "5"),
                    (*P2, "CCK", "2", "rep2", "#N/A"),
                    (*P2, "DDK", "2", "rep1", "#N/A"),
                    (*P2, "DDK", "2", "rep2", "7"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1 | rep2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 100 | -",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 2 | - | -",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | CCK | 2 | 5 | -",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | DDK | 2 | - | 7",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1 | rep2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 100 | -",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | 5 | 7",
        ),
    ),
    Case(
        # A peptide that Skyline lists under two proteins has a row under each, and counts
        # in the sum of each.
        name="peptide-of-two-proteins",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "SHAREDK", "2", "rep1", "10"),
                    (*P1, "ONLYONEK", "2", "rep1", "1"),
                    (*P2, "SHAREDK", "2", "rep1", "10"),
                    (*P2, "ONLYTWOK", "3", "rep1", "2"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | ONLYONEK | 2 | 1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | SHAREDK | 2 | 10",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | ONLYTWOK | 3 | 2",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | SHAREDK | 2 | 10",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 11",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | 12",
        ),
    ),
    Case(
        # Numbers are written as the shortest text that reads back as the same number:
        # a fraction is kept in full, a whole number has no ".0", an exponent is spelled
        # out, a zero area is a zero and not an empty cell.
        name="number-formats",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "492343.1875"),
                    (*P1, "BBK", "2", "rep1", "10438000"),
                    (*P1, "CCK", "2", "rep1", "1.5E+07"),
                    (*P1, "DDK", "2", "rep1", "0"),
                    (*P1, "EEK", "2", "rep1", "0.1"),
                    (*P1, "FFK", "2", "rep1", "0.2"),
                    (*P2, "GGK", "2", "rep1", "0"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 492343.1875",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 2 | 10438000",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | CCK | 2 | 15000000",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | DDK | 2 | 0",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | EEK | 2 | 0.1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | FFK | 2 | 0.2",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | GGK | 2 | 0",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 25930343.4875",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | 0",
        ),
    ),
    Case(
        # A document grouped by gene (skyline.group_by_gene): Skyline's protein is the
        # group, its name lists the member proteins and its gene is the gene. The row is
        # the group, with the gene in its own column.
        name="document-grouped-by-gene",
        by_gene=True,
        reports=(
            (
                "final.report.tsv",
                report(
                    (
                        "sp|P1|ONE_HUMAN / sp|P3|THREE_HUMAN",
                        "P1 / P3",
                        "GENE1",
                        "AAK",
                        "2",
                        "rep1",
                        "3",
                    ),
                    (
                        "sp|P1|ONE_HUMAN / sp|P3|THREE_HUMAN",
                        "P1 / P3",
                        "GENE1",
                        "BBK",
                        "2",
                        "rep1",
                        "4",
                    ),
                    ("sp|P2|TWO_HUMAN", "P2", "GENE2", "CCK", "2", "rep1", "5"),
                    ("crap|X_FAKE", "", "", "DDK", "2", "rep1", "6"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "crap|X_FAKE | - | - | DDK | 2 | 6",
            "sp|P1|ONE_HUMAN / sp|P3|THREE_HUMAN | P1 / P3 | GENE1 | AAK | 2 | 3",
            "sp|P1|ONE_HUMAN / sp|P3|THREE_HUMAN | P1 / P3 | GENE1 | BBK | 2 | 4",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | CCK | 2 | 5",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "crap|X_FAKE | - | - | 6",
            "sp|P1|ONE_HUMAN / sp|P3|THREE_HUMAN | P1 / P3 | GENE1 | 7",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | 5",
        ),
    ),
    Case(
        # The accession and gene columns are optional in the report, never in the tables.
        name="report-without-accession-and-gene",
        reports=(
            (
                "final.report.tsv",
                report(
                    ("TotalAreaFragment-first", "AAK", "2", "rep1", "3"),
                    columns=(
                        "ProteinName",
                        "ModifiedSequence",
                        "PrecursorCharge",
                        "ReplicateName",
                        "TotalAreaFragment",
                    ),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "TotalAreaFragment-first | - | - | AAK | 2 | 3",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "TotalAreaFragment-first | - | - | 3",
        ),
        difference="the old tool crashes on a report without the accession column",
    ),
    Case(
        # Columns are found by name: any order, and columns this program does not use
        # (here those of the QC report) are ignored.
        name="other-columns-and-order",
        reports=(
            (
                "final.report.tsv",
                report(
                    (
                        "P1",
                        "sp|P1|ONE_HUMAN",
                        "GENE1",
                        "500.5++",
                        "AAK",
                        "2",
                        "500.5",
                        "AAK",
                        "rep1",
                        "0.5",
                        "9",
                        "#N/A",
                        "FALSE",
                    ),
                    columns=(
                        "ProteinAccession",
                        "ProteinName",
                        "ProteinGene",
                        "Precursor",
                        "Peptide",
                        "PrecursorCharge",
                        "PrecursorMz",
                        "ModifiedSequence",
                        "ReplicateName",
                        "AverageMassErrorPPM",
                        "TotalAreaFragment",
                        "TotalAreaMs1",
                        "UserSetTotal",
                    ),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 9",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 9",
        ),
    ),
    Case(
        # A run with batches has one Skyline document, and so one report, per batch. All
        # of them go into the same tables. What one batch does not have is empty.
        name="two-batches",
        reports=(
            (
                "batchB_final.report.tsv",
                report(
                    (*P1, "AAK", "2", "b_rep1", "10"),
                    (*P2, "CCK", "2", "b_rep1", "20"),
                ),
            ),
            (
                "batchA_final.report.tsv",
                report(
                    (*P1, "AAK", "2", "a_rep1", "1"),
                    (*P1, "BBK", "2", "a_rep1", "2"),
                    (*P1, "AAK", "2", "a_rep2", "3"),
                    (*P1, "BBK", "2", "a_rep2", "#N/A"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | a_rep1 | a_rep2 | b_rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 1 | 3 | 10",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 2 | 2 | - | -",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | CCK | 2 | - | - | 20",
        ),
        proteins=table(
            f"{Q_HEAD} | a_rep1 | a_rep2 | b_rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 3 | 3 | 10",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | - | - | 20",
        ),
    ),
    Case(
        # Skyline lists a peptide that occurs twice in a protein once per occurrence when
        # the document was made without protein association (workflow audit item R74).
        # The lines are the same precursor with the same area, so it is counted once.
        name="precursor-repeated-under-one-protein",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "100"),
                    (*P1, "AAK", "2", "rep1", "100"),
                    (*P1, "BBK", "2", "rep1", "1"),
                    (*P1, "CCK", "2", "rep1", "#N/A"),
                    (*P1, "CCK", "2", "rep1", "#N/A"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 100",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 2 | 1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | CCK | 2 | -",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 101",
        ),
        warnings=("2 lines repeat an earlier line",),
        difference="the old tool adds the repeated line to the protein again (201, not 101)",
    ),
    Case(
        # The same precursor with another area under another protein (a peak edited by
        # hand under one of them). Each row has the area of its own protein.
        name="precursor-with-another-area-under-another-protein",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "SHAREDK", "2", "rep1", "10"),
                    (*P2, "SHAREDK", "2", "rep1", "12"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | SHAREDK | 2 | 10",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | SHAREDK | 2 | 12",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 10",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | 12",
        ),
        difference="the old tool stops: it keeps one area per precursor, whatever the protein",
    ),
    Case(
        # Two proteins of the same name are two rows when their accession differs.
        name="two-proteins-of-one-name",
        reports=(
            (
                "final.report.tsv",
                report(
                    ("DUP", "A1", "G", "AAK", "2", "rep1", "1"),
                    ("DUP", "A2", "G", "BBK", "2", "rep1", "2"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "DUP | A1 | G | AAK | 2 | 1",
            "DUP | A2 | G | BBK | 2 | 2",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "DUP | A1 | G | 1",
            "DUP | A2 | G | 2",
        ),
        difference="the old tool knows a protein by its name alone and makes one row of the two",
    ),
    Case(
        # LF line ends and a byte-order mark, as after a round trip through an editor.
        name="lf-line-ends-and-byte-order-mark",
        reports=(
            (
                "final.report.tsv",
                b"\xef\xbb\xbf" + report((*P1, "AAK", "2", "rep1", "3"), newline="\n"),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 3",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 3",
        ),
    ),
    Case(
        # Skyline quotes a field that holds a tab or a quote, and doubles the quote. The
        # tables are written the same way. Names are not ASCII only.
        name="quoted-fields-and-unicode",
        reports=(
            (
                "final.report.tsv",
                report(
                    ('"my ""best"" protein"', "P1", "GENE1", "AAK", "2", "Probe_µ1", "3"),
                    ('"my ""best"" protein"', "P1", "GENE1", "AAK", "2", '"a\tb"', "4"),
                ),
            ),
        ),
        precursors=table(
            f'{P_HEAD} | Probe_µ1 | "a\tb"',
            '"my ""best"" protein" | P1 | GENE1 | AAK | 2 | 3 | 4',
        ),
        proteins=table(
            f'{Q_HEAD} | Probe_µ1 | "a\tb"',
            '"my ""best"" protein" | P1 | GENE1 | 3 | 4',
        ),
    ),
    Case(
        # A precursor for which the document has no chromatogram in any replicate: Skyline
        # writes it once, with no replicate. It is in the document, so it has a row, and a
        # protein that has only such precursors has one too. Seen in a real run in which
        # the library had ten times the precursors that the MS files did.
        name="precursor-without-a-result-in-any-replicate",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "3"),
                    (*P1, "AAK", "2", "rep2", "4"),
                    (*P1, "BBK", "2", "", "#N/A"),
                    (*P2, "CCK", "2", "", "#N/A"),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD} | rep1 | rep2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2 | 3 | 4",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 2 | - | -",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | CCK | 2 | - | -",
        ),
        proteins=table(
            f"{Q_HEAD} | rep1 | rep2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | 3 | 4",
            "sp|P2|TWO_HUMAN | P2 | GENE2 | - | -",
        ),
        warnings=("2 lines name no replicate",),
        difference="the old tool leaves out a precursor, and a protein, without a replicate",
    ),
    Case(
        # A document with no results: Skyline writes each precursor once, with no
        # replicate. The tables list the rows and have no replicate column.
        name="document-without-results",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "#N/A", "#N/A"),
                    (*P1, "BBK", "2", "", ""),
                ),
            ),
        ),
        precursors=table(
            f"{P_HEAD}",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | AAK | 2",
            "sp|P1|ONE_HUMAN | P1 | GENE1 | BBK | 2",
        ),
        proteins=table(
            f"{Q_HEAD}",
            "sp|P1|ONE_HUMAN | P1 | GENE1",
        ),
        warnings=("2 lines name no replicate", "no replicate column"),
        difference="the old tool stops on a report without replicates",
    ),
    Case(
        # A document without a single precursor. The run is not stopped for it: the
        # tables have their header and nothing else.
        name="report-without-lines",
        reports=(("final.report.tsv", report()),),
        precursors=table(f"{P_HEAD}"),
        proteins=table(f"{Q_HEAD}"),
        warnings=("hold no precursor",),
    ),
)


REJECTED_CASES = (
    Case(
        name="no-area-column",
        reports=(
            (
                "final.report.tsv",
                report(
                    ("sp|P1|ONE_HUMAN", "AAK", "2", "rep1"),
                    columns=("ProteinName", "ModifiedSequence", "PrecursorCharge", "ReplicateName"),
                ),
            ),
        ),
        error=("final.report.tsv", "no column named 'TotalAreaFragment'", "--report-invariant"),
    ),
    Case(
        # A report exported without --report-invariant has the column names of the
        # language Skyline runs in.
        name="column-names-of-a-language",
        reports=(
            (
                "final.report.tsv",
                report(
                    ("sp|P1|ONE_HUMAN", "AAK", "2", "rep1", "3"),
                    columns=(
                        "Protein Name",
                        "Modified Sequence",
                        "Precursor Charge",
                        "Replicate Name",
                        "Total Area Fragment",
                    ),
                ),
            ),
        ),
        error=("no column named 'ProteinName'", "'Protein Name'", "--report-invariant"),
    ),
    Case(
        name="comma-separated",
        reports=(
            (
                "final.report.csv",
                b"ProteinName,ModifiedSequence,PrecursorCharge,ReplicateName,TotalAreaFragment\r\n"
                b"sp|P1|ONE_HUMAN,AAK,2,rep1,3\r\n",
            ),
        ),
        error=("no column named 'ProteinName'", "tab separated"),
    ),
    Case(
        name="column-twice",
        reports=(
            (
                "final.report.tsv",
                report(
                    ("sp|P1|ONE_HUMAN", "AAK", "2", "rep1", "3", "4"),
                    columns=(
                        "ProteinName",
                        "ModifiedSequence",
                        "PrecursorCharge",
                        "ReplicateName",
                        "TotalAreaFragment",
                        "TotalAreaFragment",
                    ),
                ),
            ),
        ),
        error=("two columns named 'TotalAreaFragment'",),
    ),
    Case(
        name="empty-file",
        reports=(("final.report.tsv", b""),),
        error=("final.report.tsv is empty",),
    ),
    Case(
        name="area-is-not-a-number",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "3"),
                    (*P1, "BBK", "2", "rep1", "1,5"),
                ),
            ),
        ),
        error=("Line 3", "final.report.tsv", "'1,5' is not a number"),
    ),
    Case(
        name="area-is-infinite",
        reports=(("final.report.tsv", report((*P1, "AAK", "2", "rep1", "Infinity"))),),
        error=("Line 2", "'Infinity' is not a number"),
    ),
    Case(
        name="line-with-too-few-fields",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "3"),
                    (*P1, "BBK", "2", "rep1"),
                ),
            ),
        ),
        error=("Line 3", "has 6 fields; the header has 7"),
    ),
    Case(
        # Two lines for one cell of the table with different areas: a peptide that occurs
        # twice in a protein, with a peak edited by hand at one of the places.
        name="two-areas-for-one-cell",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "100"),
                    (*P1, "AAK", "2", "rep1", "101"),
                ),
            ),
        ),
        error=("Line 3", "AAK (charge 2)", "'sp|P1|ONE_HUMAN'", "101", "100", "'rep1'"),
    ),
    Case(
        name="an-area-and-no-area-for-one-cell",
        reports=(
            (
                "final.report.tsv",
                report(
                    (*P1, "AAK", "2", "rep1", "#N/A"),
                    (*P1, "AAK", "2", "rep1", "101"),
                ),
            ),
        ),
        error=("Line 3", "has the area 101", "gives it (none)"),
    ),
    Case(
        # One table holds every replicate of the run, so the same replicate name in two
        # batches cannot be told apart.
        name="replicate-in-two-batches",
        reports=(
            ("batchA_final.report.tsv", report((*P1, "AAK", "2", "rep1", "1"))),
            ("batchB_final.report.tsv", report((*P1, "AAK", "2", "rep1", "2"))),
        ),
        error=(
            "'rep1' is in two Skyline reports",
            "batchA_final.report.tsv and batchB_final.report.tsv",
        ),
    ),
    Case(
        name="replicate-named-like-a-column",
        reports=(("final.report.tsv", report((*P1, "AAK", "2", "ProteinGene", "1"))),),
        error=("named 'ProteinGene'", "heading of a column"),
    ),
    Case(
        name="not-utf-8",
        reports=(
            (
                "final.report.tsv",
                report((*P1, "AAK", "2", "rep1", "1")).replace(b"rep1", b"rep\xff"),
            ),
        ),
        error=("final.report.tsv is not UTF-8 text",),
    ),
)

CASES = ACCEPTED_CASES + REJECTED_CASES
