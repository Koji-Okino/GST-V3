# Generative Structural Theory v3.188 — Laurent Coefficient Ideals for Noncoprime Pairs, Mixed Multipliers and Real Binary Forms

Final distribution · Corrected before deposit · Preprint · 2026-12-30 · DOI 10.5281/zenodo.25757866  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

The English paper is GST_v3.188_corrected_EN.pdf. Its source is paper.tex.
PROOF_ja.md gives the Japanese proof with matching equation numbers. ZENODO.md contains the registration text. The final package contains 45 files, including 44 files covered by SHA256SUMS.txt and the digest list itself. There are four theorems, 22 PDF pages, 42 numbered equations and 604 lines in PROOF_ja.md.

## Correction before deposit

This pair supersedes the earlier undeposited distribution with ZIP digest c71e732c38bb47bb37c425407a6b3b505fa622f4bdbe31d6f239c30a38e473c3. Keep the corrected PDF and archive together. The version, date, DOI and registration text are unchanged.

In the second line of (26) on page 12 the correct intersection is $P\cap v^{M-i+1}B$. The preceding cutoff admitted $b_M$. Integrating (25) gives a nonzero multiple of $b_i$ as the leading coefficient of $b_n$ at order $n-i$ for $n>i$. The distinct orders prove the asserted equality. The quotient is free over $A$ with basis $1,b_{i+1},\ldots,b_M$. The argument over the local parameter ring and the bound on the finite generating set are unchanged. The English and Japanese proofs give the same leading term explicitly.

Only (26) changed among the 42 numbered equations. The other 21 PDF pages retain the same page text and rendering. The four theorem statements, registration text, input data and four output tables are unchanged. The new check below tests the exponent even if both language versions have the same transcription error.

## Changes after review

The final texts explain why the centered derivations descend, why a is at least three, how identical exponents enter the induction and why the two-step specialization of the moment kernel works. Both texts now give the full fifth-tail identity, two boundary examples, the count proving the starting set K is nonempty and the signs at the two types of D poles. The proof uses the local rules from earlier versions. It does not assume the bound of one triangle from the residual degree six case.

In Section 5, 18 profiles are excluded from the 422 candidates of v3.187. The remaining counts by residual degree are as follows. Realizability is open.

| Degree | E = 8 | E = 10 | E = 12 | Total |
|---|---:|---:|---:|---:|
| 12 | 54 | 57 | 80 | 191 |
| 15 | 0 | 165 | 48 | 213 |
| Total | 54 | 222 | 128 | 404 |

The v3.187 status column is preserved in excluded188.tsv for direct comparison. The word retained there describes the input. Membership in excluded188.tsv records exclusion in this version. Rows 6 and 18 are numbered within the 18-row input subset. They account for the last 216 and 1,680 rejections respectively.

The 16 checks include the five earlier cross-checks and the new filtration check. The same mathematical hypotheses can be shared by different implementations. Independent peer review and a comprehensive novelty assessment remain outstanding.

## Running the checks

Extract into a new directory and run from that directory. Keep the archive outside it. Use Python with assertions enabled, bytecode disabled and the dependencies installed outside the tree. Tested on Linux with CPython 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6.

    python -B code/replay.py --full --archive ../GST_v3.188_corrected_distribution.zip

Without the archive, omit the last option and path. The driver checks the exact tree and SHA256SUMS.txt, then compares the outputs of sixteen scripts with the logs, normalizing CRLF. It uses at most three concurrent workers. Each Python process applies the lower of the existing soft limit and 1,500,000,000 bytes of virtual address space on systems with RLIMIT_AS. With one driver and three workers, these ceilings sum to at most 6,000,000,000 bytes. The overall calculation budget is 27,500,000,000 bytes. On systems without RLIMIT_AS use an external limit. No network service is needed. The two traversal checks can take several minutes. Each script may also be run separately.

## Proof calculations

    python -B code/pure188.py
    python -B code/orientation188.py

For (22), the first script computes a determinant over Q[c]. It sets d1 to one in one weight only, so the d2 exponent still identifies every column. The second uses the two-term differential recurrence for the coefficients of the fractional power and evaluates exact determinants at positive integers b. After scaling by b to the sum of row degree bounds (each B_j has degree at most j in 1/b), the result is polynomial in b. Newton interpolation uses the bound plus one points and checks another. These two methods use the same centered test.

    python -B code/mixedtail188.py
    python -B code/mixed188.py

Section 4 uses the two symbolic minors and the fifth tail identity, then the low-weight rank decisions in six unbounded families and twelve fixed pairs. The scripts verify the identities and all specialization exceptions entering the proof. The indices on the C relations in the mixed section are local to that section.

    python -B code/boundary188.py
    python -B code/reverse188.py

The first search builds complex allocations and follows the real order forward. It proves the row 6 rational identity and checks the forced level in row 18. The second partitions residual edge copies, encodes comparisons by bit masks and traverses backwards. It checks both surviving patterns and the row 18 parity obstruction. They share the same local order, residue and differential sign rules. Counts include distinguished choices. A surviving profile is a candidate only.

The input data/gap187.tsv is byte-identical to the table in v3.187. The row numbers in results/excluded188.tsv are relative to the 18 rows of degree 15 and residual degree 8 in this input. Use the following to regenerate the three classification tables outside this tree.

    python -B code/boundary188.py --out ../tables188

## Check of equation (26)

    python -B code/filtration188.py

This check reconstructs the coefficients by truncating the binomial series for U and multiplying back. It compares exact leading terms, the orders at M and M+1 and the membership cutoffs for 15,565 coefficients in all 1,442 admissible triples with H, M at most 20. Each test includes the first two coefficients above M. For H=6, M=7 and i=2 the consecutive orders are 5 and 6. The finite checks supplement the proof for arbitrary parameters on page 12.

## Additional cross-checks in the final distribution

    python -B code/roots188.py
    python -B code/free188.py
    python -B code/identities188.py
    python -B code/allocations188.py
    python -B code/transitions188.py

- roots188 uses the roots 1 and t. In weight 2a the first a+1 coefficients in t give a triangular change of basis. Cofactor expansion over Q[c] reproduces the four degrees and every rational root in pure188.log.
- free188 works in the free algebra S. It computes the node kernel from evaluation matrices and removes products of earlier kernel elements and the two tails. In coordinates (27) the node matrix is constant over all six families. In the original b coordinates it checks weights 6 through 10 in all 179 admissible pairs with H and M at most 20. These include the twelve fixed pairs.
- identities188 expands the fifth tail in individual node variables with c = 1/a. It verifies (35) and (36) after denominator clearing on grids larger than the separate degree bounds. It also checks (42) by taking the trace modulo x^2 + 16x + 64 + H. This last identity can be checked without enumerating walks.
- allocations188 multiplies sparse generating series in two ways to count all 427,974 allocations and 20,345 real multisets, row by row, before testing any order.
- transitions188 reconstructs 94,080 local transitions and checks both traversals. The 8,640 admitted cases give 86,400 differential tests. The samples use rational representatives within the sign regions justified in the paper. Neither this test nor the generating series constitutes a third full traversal.

## Supplementary calculations

    python -B code/direct188.py
    python -B code/integer188.py
    python -B code/kernels188.py

The first reconstructs results/coeff188.tsv in memory, using rational quotient reduction and a leading-coordinate test. To write that table to a separate location use the command below from the extraction root.

    python -B -c "import runpy,pathlib; pathlib.Path('../coeff188.tsv').write_bytes(runpy.run_path('code/direct188.py')['run']())"

The second uses multinomials and integer elimination with a different pivot order. In the table, inf denotes the absence of a monic multiplier, and dependent is 1 for membership. The 1,147 comparisons are finite checks. No general converse at index five or higher for coprime pairs is inferred. The third script computes multiplier kernels directly in nine coprime examples and tests generator weights by quotienting out products with the positive-weight variables. It uses the top weight f+1 from [3]. All weights above r are already in the multiplier ideal, so weights above r+e require no new generators.

## Document checks and deterministic typesetting

    python -B code/documents.py

This checks the metadata, equations, counts, classification tables, external links, page text and distributed PDF digest. For a fresh build, set TZ=UTC, SOURCE_DATE_EPOCH=1798588800 and FORCE_SOURCE_DATE=1. In a separate clean directory containing paper.tex run the following twice with pdfTeX 1.40.26 and the packages in the preamble.

    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.188_corrected_EN paper.tex

From the extraction root append the fresh PDF path to the documents.py command for a comparison of page text, external links and renderings at 100 and 200 dpi. Add --strict to require the original build hash as well. A different TeX installation can change PDF bytes or typesetting. The distributed PDF is the saved Library copy. Its bytes are used in the archive. A matching rendering and a different raw hash are reported separately when --strict is used.

- Distributed PDF SHA-256 ddab429b6562ee7719296b9553bc19d6c1273074c6b9c68cb96c5c5b30160424
- TeX output SHA-256 59b57424dfa809b616b63cc902698b474b3a83c1f623c243fe8426096ee48a90

## Direct inputs from earlier versions

The order is that of the references. The archive digests identify the copies used. Their replay checks are separate from the sixteen above. Earlier archives are unnecessary for replay of this distribution. The five archives passed 66 checks in total. The current work uses their stated results and does not reprove all of them from first principles.

1. v3.187, fourth-coefficient criterion, pure ideals, differential rules and profiles. 32326a4aac173a0d58f85b4e1dfbeef57d3179705bf2fae835f7b0d080984128
2. v3.186, minimum degree, uniqueness, moment specializations, centered tests and local exclusions. 31dbd4b534f9ef2c24e178a2117cb3a1e52435beb579416e3a87df28844c0496
3. v3.184, coefficient ring, perfect pairing, moment recursion and determinant. d40eb8f4ee04ea5340c35f2fab814b0c8e2a54b3eafefae47150799dc3bb484d
4. v3.183, label residues, real traversal and quotient of cubic differentials. 958889bc50a39cfc0efdaf151d6c6a478bdb921fef006230e77f1658ae0919be
5. v3.180, third-coefficient criterion. f5a843bcda314574afec42339405d612251e2e080d0ef52cfddf2a06e3a30835
