# Generative Structural Theory v3.140

**A Degree Bound of Eighteen for the Triple Vandermonde GCD of Five Real Binary Nonics**

Preprint · Koji Okino · SD Lab LLC · 25 December 2026 · DOI 10.5281/zenodo.25583375

Theorem 1 rules out degree greater than 18 for the real forms in the statement, using the earlier reduction to one signed order. It leaves equality open. Sections 3–5 concern the complex scheme with prescribed split degrees. The possible existence of a length-three complex scale fiber remains open. The complex part is independent of the real exclusion.

The archive contains the separately distributed English PDF GST_v3.140_EN.pdf, paper.tex, the Japanese proof in PROOF_ja.md, the registration text in ZENODO.md, and the checks below. Equation numbers coincide across the two languages. All file paths below are relative to the extraction root.

## Reproduction

Use a clean directory. Keep the Python environment outside the extracted tree. The reference environment is 64-bit CPython 3.12.16 on Linux with the versions in requirements.txt. Run with Python assertions enabled. The -B switch prevents Python from changing the extracted file list.

    python -m pip install -r requirements.txt
    python -B code/manifest.py
    python -B code/replay.py --full

The full run checks ten complete logs against results, allowing CRLF line endings. Omit --full for eight standard checks. Use --supplement for the last two only. The manifest covers every file except SHA256SUMS.txt itself. To compare the extraction byte for byte with the original archive, pass its path as an extra argument to manifest.py.

The programs import sibling modules from code/. If the environment sets PYTHONSAFEPATH or uses python -P, include the absolute path of the verified code directory in PYTHONPATH for the verification process. This also lets its child processes resolve the same modules.

The checks run sequentially. On platforms supporting RLIMIT_AS, limit.py sets a per-process address-space ceiling of 27,500,000,000 bytes or the current lower limit. Only bivariate139.py uses a pool of up to four workers. To regenerate that table serially, run python -B code/bivariate139.py --jobs 1 separately. No solver or network access is required for the checks.

## Standard checks

| File under code | What it checks |
| --- | --- |
| cert140.py | Constructs the real tests, solves the constant linear systems, checks the weak ray, expands the weighted quartic exactly and verifies 125 leading principal minors twice, before and after the shift. |
| pair140.py | Derives both pairs of rows for Theorem 2. Checks the endpoint formulas, reflection, degree bounds, coefficient identities, exact divisions and the two integer resultants in (37). |
| bivariate139.py | Recomputes all 105621 coefficients of the endpoint equation modulo 998244353 from 327 slices and checks four transverse slices. |
| norms140.py | Checks the table digest and the two multiplication determinants modulo the sextic. Both univariate degrees are retained and the monic gcd is one. |
| lines140.py | Constructs three leading forms from the integer tests, computes two Sylvester determinants and verifies their primitive gcd in (44). |
| corners140.py | Checks the 11 projective pairs of (52) along 355 lines using Laurent coefficients and integer matrix operations. Verifies the powers removed from the diagonal quotient. |
| documents.py | Checks all 57 bilingual displays, statement numbering, registration fields, reference order, command placement and data digests. |
| pdf_check.py | Compares PDF metadata, hyperlinks, all pages, both archived build logs, the complete replay command and twelve malformed commands. |

The inherited endpoint137.py supplies the 26 integer polynomials, monomial lists and column penalties. Its separate main routine belongs to the predecessor archive and uses a predecessor-only data file. This release uses it as an imported module. The bivariate table and its generating script are unchanged from v3.139. At zero-based indices i,j, data/F139.json gives the residue of the coefficient of u^i v^j in F, with 323 rows and 327 columns. The large projected resultant is not expanded.

## The real certificate

To check only the main result, install python-flint as pinned and run the following two commands.

    python -B code/cert140.py
    python -B code/cross140.py

The file data/quartic140.json contains signed decimal integers. Its keys w and c are vectors of lengths 5339 and 155 in the concatenation order of (17). G is a full 55 by 55 symmetric matrix. H is a list of seven full 10 by 10 symmetric matrices in the order F,H,I,J,L,N,O. Off-diagonal entries are used twice. The weight-one vector is b,m,a,s_F,s_H,s_I,s_J,s_L,s_N,s_O. Its products with index pairs i <= j are read in lexicographic order. Skip the pair (2,2) using zero-based indices, then append o. The sign tests are evaluated after the substitutions (13). The first seven quadratic tests are the substituted negative discriminants.

Sparse monomials in cert140.py are sorted tuples of variable identifiers. Identifiers 1 through 10 denote the weight-one vector. The four entries of W start at 11. The seven root products start at 30, so o is 36. The four entries each of U,V,Y start at 40,50,60. Signs, list order and repeated entries are specified in Section 1. The 22 eliminated variables are solved with constant pivots. Once the arrays are known the proof requires only arithmetic over the integers and rationals.

The search used a semidefinite feasibility problem with coefficient equalities in the 771 monomials of (20). The approximate solution was projected to the basis omitting a squared. After scaling by 10^14 and rounding, the ten coefficients involving a cubed times a different weight-one variable or a squared times o were corrected by a linear system. The a-to-the-fourth coefficient was already zero. The remaining errors can be corrected with symmetric entries of G because each remaining monomial occurs among the products of two basis elements. Clearing denominators gives the stored certificate. The archive certifies the result without relying on the optimizer, rounding tolerance or the path taken by the search.

## Supplementary checks

The second implementation cross140.py derives 186 tests by ordinary monic division in X and compares their coefficients with cert140.py. It uses Cramer's rule over the integers, characteristic polynomials for matrix positivity, and exact evaluation on all 771 nodes of (21). It shares the input theorem, integer certificate and arithmetic library with the first check.

The program checks140.py tests a valid positive rescaling and eight deliberate alterations using temporary copies. It also checks the local dimension sums, degrees, and direction counts. These controls are separate from the proof of the matrix identities.

## Three optional calculations outside the replay

The ten checks above use only the packages in requirements.txt. The calculations below give separate implementations for the main certificate and two endpoint computations. They use the same mathematical inputs as the paper. The reference outputs are results/realcheck140.log, results/schur140.log and results/grid140.log. All three commands run from the archive root. Keep the compiled program outside that directory.

### A third verification of (18) and (19)

    python -m pip install sympy==1.14.0
    python -B code/realcheck140.py

This check selects Python integer arithmetic in SymPy. Its only mathematical data file is data/quartic140.json. It constructs the 165 contrasts, expands a truncated geometric series in (7), generates the sign conditions and solves the four constant systems in (13). It expands the identity in the eleven free coordinates after the invertible substitution (2 x, 4 o). Fraction-free elimination checks every leading principal minor before and after the shift by 10^8 times the identity. The program imports neither cert140.py nor cross140.py.

### Local calculations over the rationals

    python -B code/schur140.py

This program rebuilds the 26 polynomials from v3.137, (23)–(34), using the stated integer divisors. It shares python-flint with the main endpoint checks. It does not read the coefficient table or import endpoint137.py or corners140.py. For each of the 355 lines in (52), it forms the first h matrix coefficients after the changes in (54) and removal of the row minima.

At a given stage, permute rows and columns so a maximal nonsingular minor of the constant matrix is in the upper left block A. Write B, C, D for the other three blocks in reading order. The Schur complement D − C A⁻¹ B has zero constant term. Dividing this block by t lowers the determinant order by its size, the nullity of the constant matrix. Successive nullities therefore give a lower bound even when the last available layer is singular. The log reports their sum through the prescribed h layers in the column r and gives the nullities in parentheses.

### The modular coefficient table and local witnesses

    g++ -O3 -std=c++17 code/grid140.cpp -o ../grid140
    python -B code/grid140.py ../grid140

Use a C++17 compiler and a Python build with four-byte unsigned int. On Windows, give the executable the suffix .exe in both commands. The Python program uses the 26 polynomials from schur140.py. It sends their coefficients, the matrix layout, the two grids and the expected values of B F to the local executable. No compiled binary is included.

The C++ program forms the 55 rows by Horner evaluation and computes the determinants by modular elimination. The Python program evaluates B and the supplied F separately by matrix multiplication. The row degrees give the bounds (857,852) for the determinant, and B F has bidegree at most (380,382). Agreement on the Cartesian product of 858 and 853 distinct field elements proves the polynomial identity modulo 998244353. Since B is nonzero modulo this prime, the test determines all 105621 coefficients of F. This argument uses no division by values of B.

The log also gives one triple (i,j,c) for each chart in (52). Here c is the nonzero residue of the coefficient of z^i w^j in the local F and i+j=m. Such a coefficient gives an upper bound m on the order in characteristic zero. Together with the integer lower bounds in (52), this confirms the local orders of F. The orders removed from the projected resultant in (46) remain lower bounds.

## Cited distributions

To check all five earlier archives, put the original distribution ZIP files of v3.119, v3.129, v3.137, v3.138 and v3.139 in a sibling directory called priors. Their names have the form GST_v3.139_distribution.zip. Then run

    python -B code/priors140.py ../priors

The expected output is in results/priors140.log. This checks archive digests, 261 internal digests, 247 English and Japanese display pairs, selected cited statements and exact inherited files. It assumes the cited theorems. The five archives are not needed to run this release's checks.

## PDF reproduction

Use a new output directory outside this tree. The reference build used pdfTeX 1.40.26 with the package versions recorded in results/tex_build_A.log and results/tex_build_B.log. Each of two clean builds uses two passes under the fixed environment in code/rebuild.py.

    python -B code/rebuild.py ../build140
    python -B code/pdf_check.py ../build140

The distributed PDF includes storage metadata. Its digest differs from the TeX output digest. The record in results/pdf_check.json identifies both and stores text and RGB image digests for all 21 pages at 100 and 200 dpi. Strict mode requires both fresh builds to match the archived TeX digest. The following option permits a different binary digest only if both fresh builds agree and all extracted text and rendered pixels match.

    python -B code/pdf_check.py --visual ../build140

The reference renderer version is pinned. A different renderer may change the extracted text or pixels even for an identical PDF.
