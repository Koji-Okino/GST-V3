# Generative Structural Theory v3.99

**Tangent Ratios and an Explicit Integer Projection for Five Binary Forms of Degree Nine**

Preprint · 21 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25416790

## Identifying the distributed PDF

Use the first row for the standalone PDF and for the PDF inside this archive. The second row describes both clean builds before storage. The two byte streams give identical extracted text and identical RGB pixels at 100 dpi on all 18 pages. The detailed record is results/pdf_check.json.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| GST_v3.99_EN.pdf | 256,686 | 9a4ef9a50c26222fbb67b73d940c8639ac97306a23ea74e130e068dd62d9dde8 |
| Clean builds A and B | 213,795 | c576ea9fcb6fdf340ec179b97e8088ae8b50de5fc6f09972ab161aa7f9e81a7b |

## Scope

The English paper is supplied as PDF and paper.tex. PROOF_ja.md contains the Japanese proof with the same 47 numbered displays. REVIEW.md lists the points to audit. ZENODO.md contains the registration text. The DOI identifies this version. Public resolution is outside the scope of the checks.

The setting is five distinct real binary forms of degree nine with one form zero, gcd one and v greater than 18, with v as in (1). The counts concern the normalized labelled set of Section 1. The inputs in data/ are the two output tables from the GST v3.98 distribution. The 80 orders in 22 classes are unchanged. Indices in the tables in this package run from 1 to 80.

1. Sections 2–4 prove Theorem 1. For a normalized tuple, use the two equalities on the first line of (6). Use q only if both hold. Otherwise use g. Formula (7) needs a single real output and requires no choice of an auxiliary real number. Its fiber bound counts both branches.
2. Page 9 gives a rank test using (24). Evaluation at the endpoint selected by (7) is injective on the kernel. A second proof uses a gcd of homogeneous multipliers. A nonzero determinant certifies algebraicity. Rank 16 is necessary for transcendence degree one. No converse is asserted.
3. Section 4 supplies the counting lemma. Sections 5–6 prove Theorem 2 for the entire family (30) with sufficiently large integer base. The displayed base is a symbolic specification. Never allocate the integer with exponent 2^64 or the matrix of size binomial(106,14). The bounds on them are proved using arithmetic on their descriptions. The scripts construct neither object.

Finiteness of every fiber does not establish finiteness of the domain. Existence, finiteness of the full set and the bound v at most 18 in degree nine remain open. None of the numerical or symbolic examples provides a realization. The scripts support the proofs by checking selected finite calculations. The paper gives the general arguments concerning derivations, minima and embeddings.

## Reproduction

Use the extracted root, with assertions enabled. The recorded versions are Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6. Use one command at a time. Where RLIMIT_AS is available, code/limit.py retains the lower of the existing ceiling and 27,500,000,000 bytes. Apply the same ceiling externally on other systems. All checks can be run offline. The equivalent Python launcher may be used on Windows.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/run.py
    python3 -B code/documents.py
    python3 -B code/pdf_check.py

The first command checks every other archive member against the manifest. The second runs seven mathematical checks sequentially and compares output lines with results/*.log. The third compares both sources, the registration metadata, the PDF and selected results. The fourth checks the distributed bytes, source, rendering record and archived logs. Exact rendering depends on the renderer version.

| Program in code/ | Scope |
|---|---|
| catalogue.py | Checks predecessor digests, the residual profile, signed classes and 2,240 signs. Reconstructs five tables. |
| row.py | Checks fixed-mark minors, complementary tangent determinants, product lists, cofactor slopes, endpoint tests and the two by two determinant. |
| matrix.py | Constructs the 17 by 17 matrix. Tests two ambient tuples and two artificial residue systems of rank 16. Checks value and derivative rows at a double root. |
| model.py | Builds the 18 equations over the integers. Checks degrees, norms, derivatives, the two tests and both substitutions. |
| branches.py | Evaluates (7) by product differentiation on four rational test inputs, cross-checks against expansion and rejects four inputs with vanishing denominators. |
| pivots.py | Checks a two-variable case of the gradient minors, two counts of unmarked monomials in each required dimension and the degree 92 threshold. |
| perturb.py | Verifies a separate curve by a seven by seven determinant and a resultant. Checks a branch approaching the bad base, the four-point interpolation determinant and the quantitative bounds. |

The function select(values) in branches.py accepts exact rational entries in the order a, b, f, f0, h, h0, i, i0, j, j0, ell, ell0, n, n0, o, o0. It returns the selected value, the two truth values, g and q. Use it only after checking the open model if a claim about a realization is intended. The auxiliary letter in the paper is xi. The polynomial ring uses H_aux for xi. The separate curve in perturb.py uses B for the projection base and L for the value denoted by Λ in (45). Its two defining equations are X − T² = 0 and a + 2T + 4X = 0.

## Regenerating the tables and PDF

Use new, previously absent directories for both exports. The first command writes candidates.txt, survivors.txt, orbits.tsv, charts.tsv and endpoints.tsv. The default catalogue check compares these data in memory to results/. For the two clean, two-pass builds use pdfLaTeX with the packages named in paper.tex. Reproduction of the exact TeX byte stream also depends on the TeX installation and fonts.

    python3 -B code/catalogue.py --export ../gst399-tables
    python3 -B code/rebuild.py ../gst399-builds
    python3 -B code/pdf_check.py ../gst399-builds

The rebuild program disables shell escape and fixes the source date. The last check compares each rebuilt PDF to the archived build hash and compares all rendered pages and text with the distribution.

## Provenance

The two directly used preprints were checked against the following distribution archives.

- GST_v3.96_distribution.zip has SHA-256 377cc57fa4c01a816a00b74bae745bc4480ffc4e37e967083d0aac4b1c94e183.
- GST_v3.98_distribution.zip has SHA-256 8360bb16f6ecc11f1789a988151f2dbdf46a6654a1ed0eb9b2ae0f6ba30774e8.

Regenerating the v3.98 results with its own catalogue.py reproduced both inputs byte for byte. The two input digests appear in code/catalogue.py. The directly used results are GST v3.96, Sections 1–4, and GST v3.98, Sections 1–6. Their full citations are in the paper and in ZENODO.md.
