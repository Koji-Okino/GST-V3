# Generative Structural Theory v3.178 — Local Generator Bounds and Equality of Obstruction Ideals for Five Binary Forms

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25716383

GST_v3.178_EN.pdf contains 32 pages, four theorems, one proposition, one corollary and 46 numbered displays. The source is paper.tex. PROOF_ja.md contains the Japanese proofs. ZENODO.md gives the deposit fields and five direct references.

## Scope

Page 2 gives the common definitions. Each section uses its own notation.

1. Pages 3–9. The map (2) has one exceptional triple (4,6,5) with a one-dimensional kernel. The proof for all indices uses coefficient comparison and integer partitions. The finite ranks are supplemental.
2. Pages 10–14. Assume an algebraically closed field of characteristic zero, rank four, g < A and b > 0 in the marked incidence with exact split multiplicities. If every nonzero local block has at most e generators, the obstruction ideals agree. This includes all cases of generator count one above height. At excess two the remaining possibility is described after (21).
3. Pages 15–20. At gap six and residual degree four in degree fifteen the real profile count drops from five to three. There can be no unmarked collision and at least one pair of poles must be nonreal. The remaining profiles are candidates. Existence is open.
4. Pages 21–31. With profile, labels and source coordinates fixed, count geometric completions up to common translation and scale. Proposition 1 gives necessary conditions in 31 choices with bound seven. Theorem 4, the corollary and the test on page 31 apply to the first choice with bound eight. That test uses the original split conditions as its final step. No choice has a lower uniform bound claimed in this version.

Page 32 gives questions and references. The proofs use earlier results as stated. The scripts check the finite arguments and selected identities. The general proofs require mathematical review.

## Inputs and tables

All five inputs are byte copies from GST_v3.177_distribution.zip, SHA-256 88ad9bba3dc316353a9dec8982a047b7c0d32e513c929d9ffc2b9ef6883dce85. The four TSV files came from results/ and minimum163.txt came from data/. Preserve leading zeros in profiles. Split order is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Each TSV has one header line.

| Path | Rows | Meaning |
| --- | ---: | --- |
| data/gap177.tsv | 465 | Includes seven prior exclusions. Only 458 rows enter the new tests. |
| data/boundary177.tsv | 59 | The previous lower boundaries. |
| data/five177.tsv | 5166 | The column bound177 remains the uniform bound for each choice. |
| data/seven177.tsv | 50 | All bounds of seven or eight. |
| data/minimum163.txt | 14 | Profiles at total real multiplicity two. |
| results/gap178.tsv | 458 | Status real denotes two new exclusions. Of 456 left, 52 retained fall under the residue test and 404 outside its scope. The edges column is in pair order. |
| results/boundary178.tsv | 57 | All remaining rows at (12,8) or (15,4). All 54 degree-twelve rows here lie outside the test. |
| results/seven178.tsv | 50 | The column id counts from one in seven177.tsv. The paired rows give the centers a,b, record k, two simple splits and groups separated by a vertical bar. The first choice of Theorem 4 is id 2. |

The two exclusions in (22) are identified by their profile strings. Row numbers below start at one after the header.

| Profile | boundary177.tsv | gap178.tsv | Walks | Variation | Reciprocal sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| 111132332332422 | 55 | 454 | 416 | 400 | 16 |
| 111223412423331 | 58 | 457 | 278 | 0 | 278 |

Both rows belong to the 54 cases in scope, so their removal leaves 52 of those and 456 of 458 overall. Neither appears in boundary178.tsv.

## Reproduction

Tested with Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6. Run either command in a clean extraction with no extra files. The second assumes the original archive is in the parent directory.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.178_distribution.zip
~~~

The runner checks SHA256SUMS.txt and compares the output of eleven scripts with the supplied logs. The archive option also compares every filename and byte against the ZIP. Assertions must be enabled. The scripts load limit.py by its resolved sibling path. The address space limit is 27,500,000,000 bytes per process on systems with RLIMIT_AS. Use an equivalent external limit where needed. PYTHONSAFEPATH=1 is supported.

| Script under code/ | Scope |
| --- | --- |
| ideals178.py | Verifies 190 minors of full column rank modulo 1009 for the 95 pairs in (13). |
| small178.py | Repeats the exact rational tests of [1] for 27 small pairs, 229 gaps, 56 semigroup members, (12) and (18). |
| real178.py | Allocates events and checks real orders, variation and reciprocal residues in (22)–(26). |
| realextra178.py | Tests all exceptions to the necessary conditions in (27) and the absence of unmarked collisions. The admissible cases are intentionally left undecided. |
| reverse178.py | Enumerates allocations by edge, traverses the tested multisets in reverse and compares actual event lists and states. Compares signs across intervals at all tested levels. |
| parity178.py | Counts the traversals in (25) and (28) by dynamic programming on ten pairwise comparisons. Reuses the allocation and real multiset generators of realextra178.py for all five profiles. |
| profiles178.py | Recomputes residual graphs for the 458 inputs, matches profiles with both real logs and verifies (29) and both profile tables. |
| records178.py | Checks the counts in (30), the list of 784 choices and all incidences used in Proposition 1. |
| coordinates178.py | Regenerates all choices from the 196 profiles. Checks the 31 coordinate systems by successive differences, the groups in (32) and the determinant identity. |
| frame178.py | Checks the frame and its inverse, repeated fixed point test, cubic and Bezoutian identities, both divisors in (40), coefficient functionals, norms and the three symmetry cases. |
| documents.py | Checks the inherited input hashes, tables, paired displays, deposit metadata, references and PDF. Also supports the separate rebuild checks below. |

The last columns of reverse178.log give the number of tested real multisets, walks and sign comparisons by level. In (28) the reverse check compares all three levels even if one already rejects a walk. The dynamic program stores the remaining event counts, the current and target orders, the signs of u and Psi, the last observed signs and variation counts for each level, and a flag for the residue test. Equal states have their multiplicities added. The closing comparison uses the last outgoing sign and the first incoming sign. No traversal or variation function from the other two implementations is called. All three methods share the geometric rules.

All 416 walks tested for variation in (25) have D = 4. A sign change count strictly greater than D rejects 400 walks with six changes and leaves 16 with four. The second profile in (25) goes directly to the reciprocal sum. Including the tested exceptions in (28) gives 2,400 rejections by variation and 392 by the reciprocal sum, for 2,792 in all. The logs provide no existence certificates. In (40) eight distinct projective roots only give candidates. The last step on page 31 checks the original conditions on all eight tuples and distinctness up to scale. For regenerating the TSVs in a separate working copy, profiles178.py and records178.py accept --write. The former uses the two verified real logs.

## Rebuilding the PDF

Copy paper.tex to two clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.178_EN paper.tex
~~~

For strict comparison use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching packages and fonts. From this extraction run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.178_EN.pdf ../B/GST_v3.178_EN.pdf
~~~

Each fresh build passed to documents.py is compared with the distributed PDF by text, URI links and RGB pixels at 100 and 200 dpi on all 32 pages. The strict option also checks the hash of the fresh build before provenance metadata was added to the distributed PDF. A different engine version, including pdfTeX 1.40.25, can change the binary hash even when all page comparisons pass. For a content check across installations, run the following command.

~~~sh
python -B code/documents.py ../A/GST_v3.178_EN.pdf ../B/GST_v3.178_EN.pdf
~~~

A content match alone does not certify a byte match. The standalone PDF and the PDF in the ZIP are identical.

| Object | SHA-256 |
| --- | --- |
| Both original builds | 90a3f59a72aa7a365888304a16a31a38e204c90e8637960e85625d70653e5473 |
| Distributed PDF with C2PA metadata | 01a9c60434a878dc52547cf31b312650c3af10872b30745e5dbdb0bd96c9d911 |
