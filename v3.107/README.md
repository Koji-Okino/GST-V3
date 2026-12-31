# GST v3.107 | Preprint

Stationary Marks and Six Movement Vectors for Five Binary Forms of Degree Nine

Koji Okino · SD Lab LLC · 21 December 2026 · DOI 10.5281/zenodo.25450230

The English preprint is GST_v3.107_EN.pdf (19 pages). Its source paper.tex and the Japanese proof PROOF_ja.md share 43 numbered displays. ZENODO.md gives the registration text. REVIEW.md describes the scope of the checks and the changes since review 122. DOI registration and publication are outside the verification.

## Scope

For the setting of (1), assume the normalized coefficient field has transcendence degree one over the rationals. If exactly ten distinct split roots move, both H and J must have two moving roots apiece. The first test removes 17 of the 47 input vectors. The second removes 24 of the remaining 30. The six survivors form four orbits under reflection. If a double root moves, exactly three quadratic splits have two distinct moving roots each. Each feasible certificate demonstrates consistency of a finite linear system. It supplies no realization.

The recovery argument of Section 4 allows repeated roots. Its input is the six labelled monic quadratics H,I,J,L,N,O in the fixed parameter. It recovers F by the kernel in (29), the singletons by cubic row spaces and the column by the normalized incidence equations. The matrix in (30) has rank 23 at a realization. Its determinant gives a necessary condition.

Sections 5 and 6 treat the full normalized model. Two extra three-planes of multiplicity eight lower the degree bound by 144 to 30,276. The bound of 136,242 on the total number of normalized labelled real points assumes finiteness. Neither existence nor finiteness has been established.

## Inputs and outputs

The input is the 47-row table results/remaining47.tsv and the height inequalities of the GST v3.106 preprint. The sixteen files listed below the archive digest in data/source_sha256.txt are byte-identical to their counterparts in the following distribution. All required inputs are included.

    ba5cadd9df233254df851f8f8578e65bc413404aaf7cd87c759edaa579303233  GST_v3.106_distribution.zip

Keep nine-digit words as text in the order ABFHIJLNO. The epsilon field indicates a moving double root. The full field lists labels with two distinct moving roots. The inherited final.tsv supplies the 141 retained inputs for the preceding tests. The 69 rows in remaining.tsv lead to the 47 inputs for Section 2. Table filenames refer to results/. The certificate paths are relative to the distribution root.

| Stage | Input | Decisions | Retained | Certificate |
| --- | --- | --- | --- | --- |
| Five projections with scalar residual | remaining47.tsv | marks.tsv | remaining30.tsv | data/marks.json |
| Six projections with linear residual | remaining30.tsv | linear.tsv | remaining6.tsv | data/linear.json |

The two decision tables report the number of columns per input. Columns are sorted lexicographically as integer tuples, removing duplicates. In the Python code plane indices start at zero. The first four coordinates are the differences E1 minus Ej for j from 2 to 5 in the paper. Next come mark valuations, with the mark first and the moving label second. The second test appends six further differences in the order of (17).

Stationary roots of the same quadratic receive arbitrary distinct serial numbers, fixed across all places. Either root can be chosen when F is stationary. Marks on A and B are omitted because each label is outside only one of (8). Partial quadratic labels contribute their stationary partner. The support limit for a moving square is one. Unions in the second test are allowed to enlarge the cone. The proof needs only that it still contains every actual local vector.

For rejection, "inequality" gives positive integer multipliers for inherited rows and "equality" gives signed multipliers for (13) and its extensions. A plane name denotes a difference relative to the first plane. For example G1.B denotes the equation for B evaluated at the root of G. After summation all height coefficients vanish, the remaining column coefficients are nonpositive, and the right side is strictly positive. For retention, "height" contains the split and projection heights and "rays" is the vector of nonnegative integer weights in the indicated sorted order.

## Verification

Use Python 3.12 with assertions enabled, SymPy 1.14.0 and PyMuPDF 1.26.6. Recorded Python version 3.12.16. Run from a clean extraction. Verification runs serially. On systems with RLIMIT_AS, limit.py caps each process at 27,500,000,000 bytes. Use the same external ceiling on other systems. Replay writes to a temporary directory outside the extraction.

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py

To compare every member against the ZIP and to verify the predecessor archive and its sixteen files directly, supply the corresponding path. The examples assume both archives are in the parent directory.

    python -B code/manifest.py ../GST_v3.107_distribution.zip
    python -B code/replay.py ../GST_v3.106_distribution.zip

SHA256SUMS.txt excludes only itself. The digest of the distribution ZIP is supplied separately.

### What replay regenerates

Of the ten TSV files in results/, final.tsv is the inherited input. Its digest is checked on every run. Providing the preceding ZIP also checks its bytes against that archive. The following nine tables are regenerated and compared byte for byte.

| Calculation | Regenerated TSV files |
| --- | --- |
| Quartic projections | pencil.tsv |
| Height inequalities | decision.tsv, remaining.tsv |
| Orders at stationary marks | transfer.tsv, remaining47.tsv |
| Five scalar projections | marks.tsv, remaining30.tsv |
| Six linear residuals | linear.tsv, remaining6.tsv |

Replay also compares nine logs. The three inherited ones are heights.log, transfer.log and lifted.log. The six new ones are marks.log, linear.log, recovery.log, nodes.log, summary.log and documents.log. The separate PDF check covers the two TeX build logs and records the comparison in pdf_check.json. The output of that comparison with two fresh builds is in pdf_check.log.

The scripts marks.py and linear.py verify generators and certificates using integers. The code in recovery.py checks polynomial identities and a determinant specialization. The checks in nodes.py cover the reflection, graph relations, free basis, symbolic linear solution, the bivariate terms at the test cuts and both branch substitutions. The script summary.py checks the examples, including both vanishing tests for 101220202, the surviving vectors and the numerical bounds. The script documents.py checks the manuscripts, registration text and English PDF. The general arguments are given in the paper.

The optional witness searches use SciPy 1.17.0 and NumPy 2.3.5. They are outside the verification path. If rerunning, keep their output separate. Different search versions may produce different valid assignments. Check any replacement with integer arithmetic. In addition to verifying validity, summary.py checks that the archived witness for 101220202 matches the specific one described in Section 3.

    python -B code/find_marks.py > ../candidate_marks.json
    python -B code/find_linear.py > ../candidate_linear.json

## PDF provenance

Two clean builds produced identical bytes. The saved standalone PDF had a different byte representation. This archive includes the saved PDF as retrieved. The extracted text and RGB pixels at 100 dpi agree with the two builds on all 19 pages using the renderer recorded in results/pdf_check.json.

| Object | Bytes | SHA-256 |
| --- | ---: | --- |
| Distribution PDF | 273570 | b9a7174ad6b36c2a551bfc7bd59bf65ffdc71e13775e9f8e7e893dd1760e31e6 |
| Clean builds A and B | 230219 | 1ed584ac7c7085869fe975a9a3063f018e5282647a03504f03fce39b83c2f110 |

Use pdfLaTeX with the packages in paper.tex. The build script creates a new directory outside the extraction and uses two passes per build, UTC and SOURCE_DATE_EPOCH 1797811200. Engine, font and package versions may affect the exact bytes.

    python -B code/rebuild.py ../build107
    python -B code/pdf_check.py ../build107

The second command checks both outputs against the recorded build digest and compares the page text and pixels with the distribution PDF.
