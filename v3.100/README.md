# Generative Structural Theory v3.100

**Three Fixed Tangent Projections and a Two-by-Two Determinant for Five Binary Forms of Degree Nine**

Preprint · 21 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25416809

## Results and limits

The input consists of five distinct real binary forms of degree nine, one zero, with gcd one. The degree v of the gcd in (2) is greater than 18. Normalize as in Section 1, with labels fixed. The split factors can have repeated roots.

- Either finite tangent ratio in (1) can be fixed in advance. Each has at most 7^16 preimages per value. Section 5 uses the cancellations in (36) before bounding the parameter degrees.
- At infinity each line through the origin in the two coefficients of (38) has at most 7^15 preimages. This counts every common zero of the two coordinates. The convention in (1) assigns each common zero to the infinite direction. The coordinates are affine linear on the 16-variable model. The question of a small base R in the five-coordinate linear family of GST v3.99 remains separate.
- Equations (9) and (13) reduce rank and determinant calculations to the two singleton roots. The new row order in (5) is significant for the sign. Every nonzero kernel pair has a cubic nonzero at all three marks.
- For a singular matrix, (46) fixes the kernel pair up to the stated normalization. Equations (40)–(45) test exactly when the prescribed moments admit a sextic row. A failure certifies algebraicity at the given point. Existence of a row alone does not construct a derivation.

The same one profile and 80 signed cyclic orders in 22 classes remain candidates. Existence, finiteness of the full normalized set and the bound v at most 18 in degree nine remain open. The synthetic systems check particular calculations. None supplies a realization. The paper gives the general arguments for arbitrary normalized realizations.

## Contents and identification

The English PDF and paper.tex give the paper. PROOF_ja.md gives the Japanese proof with the same 46 numbered displays. REVIEW.md gives a notation guide, a derivation of the intermediate matrix in (14) and fifteen detailed checks. ZENODO.md contains the registration text. DOI resolution is outside the scope of the tests.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| GST_v3.100_EN.pdf | 257,015 | 99678f8101d38c90678d5e3a9f3283225a5275b6f1f7ddc9fac14aa30c85deb6 |
| Clean builds A and B | 214,888 | faf5cee899d7f8db092d2bc7f118fbb8388e4596e5c3a8a3e6bc0d4f8944ed76 |

The standalone PDF was retrieved after storage and included in this archive. Its bytes changed during storage. Extraction and 100 dpi RGB rendering agree on all 14 pages with both clean builds. The per-page hashes, both log hashes and source digest are in results/pdf_check.json.

## Reproduction

Run from the extracted root with assertions enabled. Recorded versions are Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 and MuPDF 1.26.11. Run one command at a time. On platforms supporting RLIMIT_AS, code/limit.py keeps the lower of the existing limit and 27,500,000,000 bytes. Use the same ceiling externally on other platforms. The checks run offline with the listed dependencies installed.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/run.py
    python3 -B code/documents.py
    python3 -B code/pdf_check.py

The manifest covers every other archive member. The runner compares eight programs' output lines against the archived logs. The document check compares the registration fields, the two sources, the PDF and selected results. The last command verifies the source, distributed PDF, rendering record and archived build logs.

| Program under code/ | Checks |
|---|---|
| catalogue.py | Two input digests, profile, signed orbits, quadratic signs from the right, AGKB and BGKA cases, five regenerated tables. |
| fixed_marks.py | Products in (15)–(16), 2,240 signs counted from the left, both endpoint contradictions and the signed local determinants at G, K and M in (34). |
| dzero.py | Identities, coefficient comparisons, affine quotients, endpoint evaluations and the reduction to reflection in Section 4. |
| model.py | The 16 variables, 18 equations, uncancelled tangent equations and the earlier substitutions from GST v3.99 for comparison. |
| identities.py | Product identities, affine coefficients, the product rule in (36), both quartic equations and the two eliminations in (35). |
| projections.py | Direct expansion on five ambient inputs, both projective charts, the common zero, rejection by the full model and four denominator errors. |
| compress.py | Both simultaneous remainder maps, all five columns of (14), the last minor, signed determinants and ranks on five synthetic systems. All four kernel basis vectors are reconstructed. |
| row_lift.py | Degrees, 140 formal minors, moment signs, local identities and homogeneous division tests with roots at infinity. |

For rational data, projections(values) in projections.py takes a,b and then the linear and constant coefficients of F,H,I,J,L,N,O, in that order. Use integers or exact rationals. The default checks all open conditions and equations. It returns g, q, x8, y8, the projective output and its real encoding. The optional require_model=False is for testing expressions on ambient data only. In row_lift.py, divide_five(quadratic,numerators) accepts complete coefficient lists in ascending powers of t, of lengths 3 and five times 9. It returns a sextic quotient as seven coefficients for each successful division, or None at a failed entry. Retain high-order zeros in all input lists.

## Regenerating the six tables and the PDF

Choose fresh paths for the table directory and build directory. The first table command creates the directory. The second adds compression.tsv to the same directory. Compare these six files with results/. The PDF build requires pdfLaTeX and the packages in paper.tex. The reference engine is pdfTeX 1.40.26. Exact file and rendering hashes can depend on the local TeX, fonts and renderer versions.

    python3 -B code/catalogue.py --export ../gst3100-tables
    python3 -B code/compress.py --export ../gst3100-tables
    python3 -B code/rebuild.py ../gst3100-builds
    python3 -B code/pdf_check.py ../gst3100-builds

The build disables shell escape, fixes the source date and runs two passes in each of two clean directories. The last check compares the fresh builds with the recorded TeX output and then with the text and pixels of the distributed copy.

## Direct dependencies

The two files in data/ are copies of the candidate profile and signed words from the results of GST v3.99. Table indices here run from 1 to 80. The four distributions used for reference have the following SHA-256 digests. The titles and DOIs in the bibliography match the metadata in those archives. Their bibliographic entries appear in ZENODO.md.

| Version | Use | Distribution ZIP SHA-256 |
|---|---|---|
| v3.96 | Normalization, reconstruction and (27) | 377cc57fa4c01a816a00b74bae745bc4480ffc4e37e967083d0aac4b1c94e183 |
| v3.97 | Theorem 2 excludes reflection | 232be68d3e5246b216e422500c78ddb79508e57640830581e0da734cd503abcc |
| v3.98 | Transcendence degree, residues and semialgebraic finiteness | 8360bb16f6ecc11f1789a988151f2dbdf46a6654a1ed0eb9b2ae0f6ba30774e8 |
| v3.99 | Interpolation, derivations, catalogue, open model and isolated real zeros | 9bd63ae1ea40bd27f4893214f6143673297396dcb5103b939e804b0782ddb4f6 |
