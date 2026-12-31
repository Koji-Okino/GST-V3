# GST v3.108 | Preprint

Eleven Moving Roots for Five Binary Forms of Degree Nine

Koji Okino · SD Lab LLC · 21 December 2026 · DOI 10.5281/zenodo.25453816

The English preprint is GST_v3.108_EN.pdf (28 pages). Its source paper.tex and the Japanese proof PROOF_ja.md share 54 numbered displays. ZENODO.md contains the registration text. REVIEW.md documents review 123, revisions, and the scope of the verification. The DOI and date are supplied metadata. Publication is outside these checks.

## Main statements and scope

In the setting of (1), assume transcendence degree one for the normalized coefficient field. Sections 2 and 3 exclude all six ten-root movement vectors of GST v3.107, proving at least eleven distinct moving roots. Both proofs depend on the six-vector reduction. Only the first uses a new test on the 823 refined columns.

Section 4 proves even height for every split. For exactly eleven moving roots, its degree and cubic tests remove 77 and 6 of the 237 initial vectors. Section 5 removes all 16 remaining cases with a saturated line. Neither AJO nor BHN can have all five roots moving. The remaining 138 vectors in 70 reflection classes pass these necessary tests. Their realizability is open.

Sections 6 and 7 apply to the full normalized model. Two additional three-planes and fifteen surfaces at infinity reduce the bound from 30,276 to 30,078. The bound of 135,351 for the total number of normalized labelled real points assumes finiteness. Existence, finiteness and the degree-nine inequality in general remain open.

## Source files

This package uses both completed distributions. The list in data/source_sha256.txt gives the archive digest followed by the corresponding inherited entries, 32 from v3.107 and 2 more from v3.106. The second group supplies the signed orders and the double-root assignment table. The needed files are included. The archives themselves are optional for replay.

    baefce69c0a3445f9c8207fb5ba73d6c3ebe2994dd907f5cd79fb6c60a95515e  GST_v3.107_distribution.zip
    ba5cadd9df233254df851f8f8578e65bc413404aaf7cd87c759edaa579303233  GST_v3.106_distribution.zip

## Reading the data

Keep movement vectors as nine-character strings in order ABFHIJLNO. The epsilon field indicates a moving double root. The full field lists splits with two distinct moving roots. The paths below are relative to results/.

| File | Rows | Meaning |
| --- | ---: | --- |
| remaining6.tsv | 6 | Last ten-root list from v3.107 |
| contact.tsv | 6 | Side, labels and generator counts in (8)–(10) |
| eleven.tsv | 237 | All eleven-root inputs and Section 4 decisions |
| saturated16.tsv | 16 | Reflection representative and Section 5 argument for each exclusion |
| remaining138.tsv | 138 | Final eleven-root list after Section 5 |

In contact.tsv, positive_contact counts columns with positive u_SY and positive_gap counts columns with positive E_T minus E_1. The program regenerates the columns by the v3.107 cone construction. A column carries four differences E_1 minus E_j, the contact coordinates and six differences E_1 minus E_P. A moving square has contact capacity one. The inherited summary.log, marks.log and linear.log describe the earlier stage, before the new double-zero argument.

In eleven.tsv the status degree or cubic records an exclusion under Theorem 2. The status open is intermediate and denotes the sixteen inputs to Theorem 3. All sixteen are excluded there. The status free means there is no saturated line. Only these rows are in remaining138.tsv. The two reflection-fixed vectors are 111020222 and 111222200.

The centers field lists every saturated line. Multiple results are separated by vertical bars in the same order. For each line, degrees gives the labels and D_X values outside the center, step is the required divisor of n and cap its upper bound. The last field gives the two labels in a cubic test, a list of possible n, or a dash when inapplicable. The program saturated.py checks the eight representatives of (26), their reflections and the algebraic identities. Grouping roots, field degrees, descent and nonvanishing are justified in the paper.

The center named Q in centers.py and centers.log is the surface Sigma of (40). The labels Z,S,D in extra.py are the starred surfaces of (50). These two programs check the parameter identities and the specified local specializations. Generic multiplicities follow by the open conditions and regular sequences of Section 6. The separation test in extra.py substitutes generic parameters into necessary equations for each target center. It checks the 17 new centers against one another in both directions and each of them against 23 earlier centers. It does not compute the local lengths at generic points. The proof of those lengths is in the paper.

For readers using plain text extraction, the first line of (53) is reproduced here with explicit multiplication and exponentiation.

    B = (((24 * 2^4 * 3 - 4) * 3 - 4 - 68 - 4) * 3 - 12 - 4 * 3 - 54) * 3

Here ^ denotes exponentiation. The equivalent Python expression using ** appears in code/bounds.py.

## Running the checks

Recorded environment uses Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 and MuPDF 1.26.11. Use a clean extraction with assertions enabled. The scripts run serially, with temporary output outside the archive tree. The scripts use a ceiling of 27,500,000,000 bytes or a lower existing limit on systems with RLIMIT_AS. The release run used a shell limit of 26,855,468 KiB. Use the same external resource limit on other systems.

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py

For direct byte comparisons, place the archives in the parent directory and run the following commands instead of the first two above.

    python -B code/manifest.py ../GST_v3.108_distribution.zip
    python -B code/replay.py ../GST_v3.107_distribution.zip ../GST_v3.106_distribution.zip

The digest list SHA256SUMS.txt covers every member except itself. The ZIP digest is supplied separately. Replay checks 15 job logs and regenerates 13 of the 15 TSV files. The two input tables final.tsv and f_assignments.tsv are checked against their digests. Three PDF-related logs and pdf_check.json are checked separately. The replay includes the inherited jobs and the new programs contact.py, eleven.py, centers.py, extra.py, saturated.py, bounds.py and documents.py.

## PDF provenance

The stored standalone PDF was retrieved and included in the archive byte for byte. Storage changed the internal representation of the PDF. Both clean two-pass builds agreed byte for byte. Text and RGB pixels at 100 dpi agree with the retrieved PDF on every page using the renderer above.

| Object | Bytes | SHA-256 |
| --- | ---: | --- |
| Distributed English PDF | 317299 | aa9ebd7b52fbed3061a80f72461b3ba7b6b33aeafa605630bd351cea755d14ab |
| Clean builds A and B | 269656 | 42a99397702d8444a66c654dd227ea0525019e7e3d79972a70ab6e76a4e3d30c |

Use pdfLaTeX with the packages in paper.tex. The script requires a new output directory and fixes SOURCE_DATE_EPOCH to 1797811200 in UTC. Engine, font and package versions can affect the byte comparison.

    python -B code/rebuild.py ../build108
    python -B code/pdf_check.py ../build108
