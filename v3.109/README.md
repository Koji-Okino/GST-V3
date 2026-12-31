# GST v3.109 | Preprint

Twelve Moving Roots for Five Binary Forms of Degree Nine

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25453845

The English preprint GST_v3.109_EN.pdf has 16 pages. Its source paper.tex and the Japanese proof PROOF_ja.md share all 26 numbered displays. ZENODO.md contains the registration text. REVIEW.md describes the scope of review 124, subsequent changes and verification history. The DOI and date are supplied metadata. Archiving these files is separate from publication.

## Claims and inputs

Under (1) and transcendence degree one, Theorem 1 rules out all 138 eleven-root vectors retained in v3.108. Sections 2–4 exclude 69 reflection classes by zero contacts. Section 5 deals with the remaining fixed word using two linear residuals, 62 columns and complete cancellation. At equality in the new bound, the initial 140 words reduce to at most 59, in 32 classes. The search for twelve-root exclusions was selective. Retention certifies no feasibility.

Theorem 2 uses the full normalized model without the transcendence hypothesis. It lowers the degree bound from 30,078 to 30,042. The total bound of 135,189 for normalized labelled real points assumes finiteness.

The archive includes 15 files unchanged from GST_v3.108_distribution.zip. The first line of data/source_sha256.txt gives the predecessor archive digest, followed by the 15 member digests. The archive itself is optional. The preceding theorems, including completeness of the eleven-root input and the signed-order restrictions, are mathematical inputs.

## Reproduction

Use Python 3.12 with assertions enabled. The reference environment used Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 and MuPDF 1.26.11. For the strict PDF comparison use matching font, TeX and renderer versions. Only the last two commands below need a new TeX build. Use separate directories for extraction and building. From the extracted directory run

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py
    python -B code/rebuild.py ../build109
    python -B code/pdf_check.py ../build109

An optional argument to manifest.py is the received distribution ZIP. An optional argument to replay.py is the original v3.108 ZIP. A build directory must not already exist. Use pdfLaTeX with the packages listed in paper.tex. The recorded build used pdfTeX 1.40.26 from TeX Live 2025/dev on Debian and SOURCE_DATE_EPOCH=1797897600. The TeX logs and results/pdf_check.json distinguish the two matching clean builds from the distributed PDF. The latter was read back after storage. All page texts and all 100 dpi RGB renderings must match.

The replay uses no network or optimizer. It checks the inherited digests, nine computation logs and nine regenerated TSV files. The limit module enforces an address-space ceiling of 27,500,000,000 bytes where RLIMIT_AS is supported. Keep the same memory ceiling externally on other platforms. The reference checks run serially and use a temporary directory. Inherited modules are used as libraries. Their historical command-line entry points may require earlier files outside this package. Use the commands above for this version.

## Reading the certificates

Keep words as nine-character strings in order ABFHIJLNO. A full quadratic has two distinct moving roots. Epsilon is one exactly for a moving square on F. Epsilon zero includes stationary squares. The two movement lists are generated separately.

| File | Rows | Contents |
| --- | ---: | --- |
| results/remaining138.tsv | 138 | Eleven-root input from v3.108 |
| data/routes11.tsv | 69 | Eleven-root representatives with zero contacts |
| results/square62.tsv | 62 | Columns for the last fixed representative, without tests A and B |
| results/initial12.tsv | 140 | New enumeration using the 48 orders and 212 assignments |
| data/routes12.tsv | 42 | Twelve-root representatives with zero contacts |
| results/remaining59.tsv | 59 | Twelve-root words still open, each with its representative |
| results/checked11.tsv, checked12.tsv | 69, 42 | Reflections, tests and counts before and after pruning |
| results/stages11.tsv, stages12.tsv | 173, 159 | Counts, deletion types and digests by stage |
| results/deletions11.tsv, deletions12.tsv | 2,472, 7,430 | Per-column witnesses by round |

Digits 1–6 in cuts are the indices of the second row of (8), in order. An underscore means the base stage suffices. The allmarks flag appends the available stationary singletons A and B after the ordinary marks. A mark such as G1 denotes the first stationary root of G. The zero field G1.I asserts that the contact of the moving part of I at that mark vanishes on every final column. The two roots of a stationary simple quadratic may be indexed in either order. For stationary F only one mark is used.

Stage zero uses marks.rays. Subsequent stages use linear.extend on the preceding survivors. Sort integer tuples lexicographically, beginning with index zero. A stage digest hashes the ASCII tab-separated incoming columns, each terminated by LF and without a header. The four initial coordinates are E1 minus Ej. Next are the contact coordinates in mark-major order, and lastly E1 minus each chosen projection minimum. These signs also apply to the plane headers in square62.tsv.

Round zero checks excess support. Later rounds delete simultaneously. A test A entry gives a negative score with no compatible positive term. The mark e denotes the second family in (13). A test B entry specifies the mark, target and a comma-separated list of spanning rows. The implementation takes the first applicable witness. Counts attributed to a test may depend on this convention.

## How the checks fit together

1. The main computation in motion.py and local.py creates the nine output tables using integer columns and rational row spans. The example in Section 4 has its own test in example.py.
2. The program trace.py checks the sufficiency of each recorded witness using masks, cofactors and ranks by minors. It shares the earlier column generators with motion.py.
3. The program recheck.py constructs the 45 planes from (2), derives the basic solutions by row reduction and the positive dependencies from one-dimensional nullspaces, and reconstructs the columns for all 332 stages without the earlier generator routines. It checks every incoming digest, the 9,902 deletion witnesses and the 111 specified zero contacts. The last fixed word is tested separately against all 62 columns. The script also checks the row and factor sets in (19).
4. The program counts.py obtains the label sets in [4, (5)] from the 48 orders and 212 assignments. It enumerates partial, full and singleton sets separately. It checks the two twelve-root lists and Table (20) using the 42 selected routes. The validity of the sign restrictions and completeness of the inherited lists are inputs.
5. The file separate.py verifies one polynomial using necessary relations for the 40 earlier centers from the five cited papers. The listed relations are sufficient for the separation. The file two.py checks the 17 identities on each cone, the transverse minor and the coefficient in (24) symbolically.
6. The program grid.py starts from the affine equations in lifted.py. It homogenizes them again and uses integer determinants. On o = 1, scale all coordinates by n. The determinant has homogeneous degree 14 and the coordinates have bidegree at most (3, 1) in (n, Y0). After scaling, degrees at most (42, 14) suffice. A grid of 43 by 15 distinct rational values proves the polynomial identities by interpolation. It includes points where the minor vanishes. Generic nonvanishing follows from (23).
7. The file documents.py checks the metadata, the two manuscripts, PDF text and bookmark destinations. The separate pdf_check.py compares the clean builds with the distribution. The packaged proofs cover the passage from finite checks to all places, complete cancellation, scheme closure, local lengths and the choice of general cuts.

## Distribution and build

The standalone PDF and the ZIP member both use the file read back after storage. Their internal representation differs from the reproducible pdfLaTeX output. The results/pdf_check.json record identifies both versions, both build logs and the page fingerprints. The manifest covers every file except SHA256SUMS.txt itself. The scripts need no online services.
