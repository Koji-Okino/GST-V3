# Generative Structural Theory v3.181 — Equality of Obstruction Ideals at Generator Excess Three for Five Binary Forms

Final distribution • Preprint • 2026-12-30  
Koji Okino • SD Lab LLC • ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25721083

## Scope

Theorem 1 concerns the marked incidence over an algebraically closed field of characteristic zero, in rank four with g < A and b > 0. In this setting the obstruction ideals agree if the generator excess is at most three. Pages 3–10 treat coprime exponents and pages 11–14 treat the four noncoprime pairs remaining in v3.180. Theorem 2 on pages 15–19 gives necessary conditions on the last real profile in degree fifteen at gap six and residual degree four. Theorem 3 and the subsequent restrictions on pages 20–24 concern the 24 paired choices with upper bound seven.

Realization of the remaining profile, equality for arbitrary generator excess and attainment of the largest completion bounds remain open. Supplementary checks share mathematical inputs with the main proofs and do not constitute independent peer review.

## Changes since research draft 01

All three theorem statements, the 60 numbered displays, five tables, registration fields and numerical bounds are unchanged. Pages 3 and 7–10 clarify the order of normalization, distinguish the first surviving weight from the candidate in (15), and give the lifting and truncation estimates. Pages 11 and 14 spell out the offsets, parity, the second polar coefficient for (4,6,7) and the boundary at k = 3. Pages 15, 18–19 and 23–24 explain the discriminants, the order test, the strip coordinates and the local cancellations. The reproduction command on page 25 is on its own line.

The replay adds exact local calculations, checks (30) and the order information used after (44), and prints the fourteen independent choices. The ordered IDs are compared with both proofs and the PDF.

## Contents and replay

The 25-page English PDF is accompanied by its source paper.tex, a Japanese proof PROOF_ja.md with matching displays (1)–(60), registration fields in ZENODO.md, five inputs under data/, the programs under code/ and tables and expected output under results/. The manifest SHA256SUMS.txt covers the other 39 files. The ZIP contains 40 regular files, with paths relative to its root.

Use a clean extraction and a trusted environment. Tested with Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6. Assertions must be enabled. On systems with RLIMIT_AS the soft ceiling is at most 27500000000 bytes per process. The computations need no network connection. Run from the extraction root.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.181_distribution.zip
~~~

The second invocation compares every member with the original ZIP in the parent directory. The runner checks the manifest, launches eleven scripts and compares output with the corresponding logs after newline normalization. The files in the tree must be unchanged. Use a separate working directory for TeX output or extra logs.

## Proof checks

| Program | What is checked |
| --- | --- |
| trace181.py | Derivatives, traces and commutator rows for (8)–(13). The two polynomials have 168 and 192 nonzero coefficients of negative sign. The internal q is the variable u in the paper, r is f minus u, s is e plus m and l is lambda. |
| direct181.py | Rational ranks in the original coefficient spaces at 16 higher gaps. Six tests in degree four use m = 9, 11, 13 and two choices of the next coefficient for each. |
| noncoprime181.py | Compute relation bases, then all nine symbolic determinants for (22)–(29). The variables s and j are those of the paper. The code uses g for the parity and N for n in (26)–(27). An extra 39 rational rank tests use unprojected coefficient spaces for m < s ≤ m + 12. |
| local181.py | Multinomial coefficients and sparse elimination over the rationals for 28 formal inputs to (2). The stopping rules are below. |
| ord180.py | Repeat the preliminary order exclusions of v3.180. |
| wind180.py | Repeat the v3.180 sign and orientation tests, going from 315 multisets through 1156, 232 and 200 traversals. |
| order181.py | Select the representative labelling with two marks at 25. Reflection symmetry cuts 50 traversals to 24. Agreement of the two signs of R leaves six. Check angular identities, coefficients at infinity, the cubic and its discriminant. |
| paired181.py | Reconstruct coordinates from the indicators for all 24 choices. Verify 91 of 96 bases, 14 independent quadruples and the two restricted ID lists on page 24. |
| identities181.py | Check the quartic cancellation constants, obtain the cubic discriminant directly from squared moduli, and check alternating rows, coefficients and the Sylvester determinant. |
| tables180.py | Check input digests, regenerate the inherited tables and compare every row. |
| documents.py | Check publication fields, citations, paired equations, logs, tables and PDF contents. Optional arguments compare independently typeset copies. |

For a short check of the main theorem run the following three programs. The first and third verify symbolic steps. The middle one supplies finite examples. No finite sample is used to infer a general identity.

~~~sh
python -B code/trace181.py
python -B code/direct181.py
python -B code/noncoprime181.py
~~~

## Exact local tests

The inputs are formal series at a point. These examples do not assert that a global tuple realizes the block. The program computes the coefficient of each monomial directly from the multinomial formula for a fractional power. It first spans the image of the maximal ideal times the local obstruction ideal through the stated cutoff. Every monomial multiplier of positive weight is included up to that cutoff. The increase in rank on adding the generator columns is printed with the last nonzero index. All ranks use exact rational arithmetic.

- For e = 4, all monomials of weights N − e + 1 through N are tested for membership in that image modulo weights above N. Let T denote the ideal of weights at least N − e + 1. Every monomial of weight greater than N factors as a variable of weight at most e times a monomial in T. Thus T is contained in the sum of the tested ideal and the maximal ideal times T. Nakayama applied to the image of T in the quotient proves the cutoff sufficient. Each class is tested separately before the rank increase is measured.
- For e = 6 or 8, take F = t^m + t^s and either G = 0 or G = t^q. Here L in (3) is a nonzero multiple of t^(s+e). For a pure power of order a, comparison in e W (W^(a/e))' = a W' W^(a/e) expresses coefficients from index e on by positive-weight multiples of earlier polar coefficients. The putative constant term at index e has multiplier zero. Apply this to L and to nonzero G. By the integral identity after (14), the classes of F at indices 1 through 2e − 1 except e, together with those of G at indices 1 through e − 1 when present, span all classes. All higher indices vanish. The test at N = s + 2e − 1 proves independence of that entire spanning list in a finite quotient, hence in the full class space. No assumption of finite colength is used for these seven examples.

For the eighteen quartic tests let m = 9, 11, 13, f = 3m − 4 and s = 2m − 8. Take F = t^m + t^s + a t^(f−12). The choices for G, numbered 0, 1 and 2, are zero, t^(f−4), and t^(f−4) + t^f. The cutoff is N = f + 6. The other ten tests take F = t^m + t^s with q = s + j − 3, G = t^q when q < s + e and G = 0 otherwise.

| Inputs | Count | Generator count | Last index |
| --- | ---: | ---: | ---: |
| Quartic, a = 0 | 9 | 6 | 7 |
| Quartic, a = 10/9, 14/11 or 18/13 respectively, cancelling the prefactor of (20) | 9 | 5 | 6 |
| (e,m,s,j) = (4,6,7,5), N = 21 | 1 | 6 | 5 |
| (4,6,7,7), N = 23 | 1 | 5 | 6 |
| (4,10,11,7), N = 27 | 1 | 6 | 7 |
| (6,9), j = 8, s = 11 or 14 | 2 | 15 | 11 |
| (6,9), j = 9, s = 10 or 11 | 2 | 10 | 11 |
| (8,12), j = 11, s = 13, 14 or 15 | 3 | 14 | 15 |

Only eleven of the 28 inputs have generator count e + 2. The seven inputs with e = 6 or 8 all have larger counts. None of the finite tests replaces the symbolic proof.

## Inherited data

Source archive GST_v3.180_distribution.zip  
SHA-256 f5a843bcda314574afec42339405d612251e2e080d0ef52cfddf2a06e3a30835

The direct mathematical dependencies are v3.180 for the remaining gap cases, the critical boundary and the two applications, v3.179 for excess two and the first two classes, v3.178 for normal forms and the two projectivities, v3.177 for the global degree estimate, and v3.176 for independence at the first indices. The cited distributions are not needed for a replay of this archive.

The files in data/, the five tables below and the programs limit.py, ord180.py, wind180.py and tables180.py are byte copies from this archive. The inherited table names and versioned columns are retained because this version changes neither the profile count nor the uniform bounds. In particular, the exclusion and five improvements reported in tables180.log are v3.180 results. The surviving orders in order181.log are necessary conditions on the profile, not a count of realizations.

| Table in results/ | Rows | Interpretation |
| --- | ---: | --- |
| gap180.tsv | 455 | One exclusion, 50 retained in scope, 404 outside, leaving 454 |
| boundary180.tsv | 55 | 54 at degree twelve and residual degree eight, one at degree fifteen and residual degree four |
| five180.tsv | 5166 | Five-record choices among 196 profiles, with stable IDs where applicable |
| seven180.tsv | 40 | 37 choices with bound seven and three with bound eight |
| improvements180.tsv | 5 | Changes from v3.179 to v3.180 |

## Rebuilding the paper

Copy paper.tex into clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798588800, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run twice

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.181_EN paper.tex
~~~

Run either comparison below from the ZIP extraction. Both check all pages for identical extracted text, URI targets, link locations and RGB pixels at 100 and 200 dpi. The second also checks the original build hash. For binary reproducibility use pdfTeX 1.40.26 with matching packages and fonts. Other environments, including pdfTeX 1.40.25, can produce a different hash even if page contents match. The content comparison is available without --strict.

~~~sh
python -B code/documents.py ../A/GST_v3.181_EN.pdf
python -B code/documents.py --strict ../A/GST_v3.181_EN.pdf ../B/GST_v3.181_EN.pdf
~~~

The standalone PDF and the one included here have identical bytes. The stored PDF carries C2PA provenance metadata.

| PDF | SHA-256 |
| --- | --- |
| Original two-pass build | c4232ecda563fa8a5d593538f639ca6f45b56985dde70a3c4785f62f436d02e4 |
| Stored copy | 51bf7a0611ce93e43546094976c32d8d5520a14dd6f57cfdb8ce39009ba00bd3 |
