# Generative Structural Theory v3.176 — Real Pole Signs at Gap Six and Recovery of Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25716318

GST_v3.176_EN.pdf contains 28 pages, three sections, four theorems, two lemmas and 57 numbered displays. The source is paper.tex. PROOF_ja.md contains the Japanese proofs. ZENODO.md provides the deposit fields and the three direct references.

## Scope

1. Pages 2–7. Real rank four at gap six. At n = 12 the residual degree is between 6 and 12. At n = 15 the bounds are 4 and 12. A residue argument excludes one profile and real orders and signs exclude twelve more. Of the 478 inherited candidates, 465 remain, including all 404 outside the test. These are necessary conditions. The existence of a realization remains open.
2. Pages 8–19. For nonics at d = 18 with fixed profile, labels and source coordinates, 34 bounds decrease. Three choices still have bound eight, all with three collinear simple splits. A bound counts distinct geometric completions up to translation and scaling. It need not be attained.
3. Pages 20–27. In the marked incidence with g < A and b > 0 we study a Laurent ideal with one more generator than its height. Theorem 3 gives sufficient conditions for equality. Theorem 4 concerns a local ideal of colength eleven and a proper subideal of colength twelve. It gives no counterexample to global equality.

Page 28 gives questions and references. All three earlier papers are used as stated. The scripts test finite arguments and identities. The general proofs require mathematical review.

## Inputs and outputs

All five files in data/ are byte copies from GST_v3.175_distribution.zip, SHA-256 fbd93c4fe211805fedc5c9b7a2de2bfbaa1ad7d7aff13c121e2c4c4f3c5ca105. The four TSV files came from results/ and minimum163.txt from data/. The 603-row gap175.tsv contains 125 prior exclusions. Only the 478 retained or outside rows enter this version.

The split order is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Preserve leading zeros in profiles. Each TSV table has one header line. Read the comma-separated names in the observed field as a set.

| File under results/ | Rows | Meaning |
| --- | ---: | --- |
| gap176.tsv | 478 | The 61 retained and 404 outside rows remain. One row is excluded by reciprocals and twelve by signs. The edges column gives multiplicities in pair order. |
| four176.tsv | 5 | Remaining profiles at E = 4, all in degree 15. |
| five176.tsv | 5166 | The two individual bounds and the method of improvement. A dash denotes inheritance. |
| witnesses176.tsv | 34 | One row per improved choice. |
| eight176.tsv | 3 | The residual choices at bound eight. The last three columns give the collinear triple. |

For linear and matching, x has two inner records listed in data1. The simple split s gives the second graph. For linear, data2 is the sole record in its plane. For matching, data2 lists the counts of records with both or at least one equal height. For triples, x is the first collinear split and s is another. The last two fields list T and T' in (24). For three-tests, data2 is the zero-based row in data/eight175.tsv, with the assignments in the order specified on page 14. Dashes mark unused columns.

## Reproduction

Tested with Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6. Use a clean tree without extra files, including bytecode caches. From the root run either command. The second assumes the original archive is one directory above the extraction.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.176_distribution.zip
~~~

The runner checks the exact manifest, then compares the standard output of nine scripts with their logs under results/. The archive option also checks every path and byte of the ZIP against the extraction. Assertions must be enabled. Each entry point loads limit.py by its resolved sibling path. Both commands work with PYTHONSAFEPATH=1, without adding the script directory to PYTHONPATH. The address space ceiling in code/limit.py is 27,500,000,000 bytes per process on platforms with RLIMIT_AS. Use an equivalent external process limit where this facility is absent.

| Script under code/ | Connection with the proof |
| --- | --- |
| identities176.py | Checks the frame, residues, edge allocations, signs and cubic expression in (1)–(6). |
| real176.py | Enumerates the labelled complex allocations and real events of (7)–(12). Checks each edge budget. In addition to (11), the forward test runs without the endpoint condition for all 2,275 combinations of a real multiset and an eligible starting label. |
| reverse176.py | Enumerates the unmarked collisions first and solves both degree equations on each edge. Uses a separate real selection and a backward traversal. Compares the full sets of 32,745 labelled allocations and 471 real multisets with the forward implementation. |
| profiles176.py | Recomputes residual edges from vertex degrees and checks all 478 inherited profiles and the short list. |
| records176.py | Recreates all five-record choices, checks the projections and the first three tests in (14), then compares all bounds, witnesses and the short list. |
| extra176.py | Uses successive differences of indicator entries to verify all eight cases of (28)–(39), including the constants in the two wedge cases. |
| gaps176.py | Checks the coefficient ratios and ranks in (43)–(44) for 280 triples, then tests 105 gaps and the signed Jacobian identity in fourteen sample quotients. |
| local176.py | Computes the initial quotients, Laurent coefficients and differential congruence in (53)–(57). |
| documents.py | Verifies the deposit fields, references, input hashes, tables, paired displays and the PDF. Also supports the optional strict comparison below. |

The log from real176.py lists n, profile, allocations, distinct real multisets after pruning and number admitting a walk, in the order of (12). The supplied tables are checked in memory. In a separate working copy the optional --write argument of profiles176.py or records176.py regenerates the corresponding TSV files. The profile script uses results/real176.log, which replay.py first compares against a fresh run.

The reverse check loads the forward code to compare outputs. Its own enumerator assigns the unmarked points first. If an edge has residual degree t left after that assignment, the counts on the edge satisfy B + 2C + D + X + 2Y = w and D + 2X + Y = t. Both implementations use the local types and sign rules of Section 1. Agreement tests the implementation of those rules.

For (43)–(44), the tests use 2 ≤ e ≤ 8, e < m < 3e with e not dividing m, and 1 ≤ k < e. They expand the normalized power, check the factor r in the coefficient comparison and verify a rank increase of one. The two lemmas on pages 21–24 give the general arguments.

## Rebuilding the PDF

Copy paper.tex to two clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.176_EN paper.tex
~~~

For strict comparison use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching packages and fonts. From this extraction run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.176_EN.pdf ../B/GST_v3.176_EN.pdf
~~~

Each fresh build passed to documents.py is compared with the distributed PDF by text, URI links and RGB pixels at 100 and 200 dpi on all 28 pages. The strict option also checks the hash of the fresh build before provenance metadata was added to the distributed PDF. A different engine version can change the binary hash even when all page comparisons pass. To compare content across installations, use the same command without --strict. A content match alone does not certify a byte match. The standalone PDF and the PDF in the ZIP are identical.

| Object | SHA-256 |
| --- | --- |
| Both original builds | b944f168ca15cdddf8e00befe71bbe1a462886224f741a8e86872923ca4e2291 |
| Distributed PDF with C2PA metadata | 926e4487ee7e06a3c7b76f88a281d56fd40aa551c6b502f8a361da6ed9c21b70 |
