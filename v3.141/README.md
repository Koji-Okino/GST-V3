# Generative Structural Theory v3.141

**Equality Profiles and Endpoint Multiplicities for Five Binary Forms of Degree Nine**

Preprint · Koji Okino · SD Lab LLC · 25 December 2026 · DOI 10.5281/zenodo.25603172

The real part gives necessary conditions at equality in v3.140. Its 978 surviving profiles are candidates up to relabelling. The complex part fixes the earlier split degrees independently and allows nonreduced fibers. Neither attainment of degree 18 nor existence of a length-three scale fiber has been established.

The archive includes the standalone English PDF GST_v3.141_EN.pdf, paper.tex, the Japanese proof in PROOF_ja.md, registration details in ZENODO.md, the data, source code and verification logs. All 59 numbered displays correspond exactly across the two languages.

## Reproduction

Use a clean directory. Keep the Python environment outside the extracted tree. The reference environment is 64-bit CPython 3.12.16 on Linux with the versions in requirements.txt. Run with Python assertions enabled. The -B switch prevents Python from changing the extracted file list.

    python -m pip install -r requirements.txt
    python -B code/manifest.py
    python -B code/replay.py --full

The full run checks ten complete logs against results, allowing CRLF line endings. Omit --full for six standard checks. Use --supplement for the last four only. The manifest covers every file except SHA256SUMS.txt itself. To compare the extraction byte for byte with the original archive, pass its path as an extra argument to manifest.py.

The programs import sibling modules from code/. If the environment sets PYTHONSAFEPATH or uses python -P, include the absolute path of the verified code directory in PYTHONPATH for the verification process. This also lets its child processes resolve the same modules.

The checks run sequentially. On platforms supporting RLIMIT_AS, limit.py sets a per-process address-space ceiling of 27,500,000,000 bytes or the current lower limit. Only bivariate139.py uses a pool of up to four workers. To regenerate that table serially, run python -B code/bivariate139.py --jobs 1 separately. No solver or network access is required for the checks.

## Standard checks

| File under code | Operation |
| --- | --- |
| profiles141.py | Reconstructs 1054 profiles, applies 70 quadratic rows, searches signed words and checks each returned word again including closure. Confirms the 978-row table byte for byte. |
| affine141.py | Builds the two affine pairs on the exceptional branch and performs both integer eliminations in Section 3. The program indexes the four coefficients from zero, the paper from one. |
| line141.py | Checks the factorization, all nine exceptional pairs, the two resultants and their primitive gcd in Section 4. |
| weighted141.py | Uses the ordinary bounds from v3.140 and checks all 162 additional curves, monomial products, jet lengths and orders. The columns q, d and r in its log refer to equation (54). |
| documents.py | Verifies the fixed metadata, paired displays, file digests, commands and seven threshold calculations. Checks the product ideal, interpolation exponent and colength in both proofs of Corollary 1 for every k from 1 to 18. |
| pdf_check.py | Checks the distributed PDF against the record and both build logs. Tests 12 malformed command lines. |

## Supplementary checks

| File under code | Operation |
| --- | --- |
| coeff141.py | Expands the quotients of (30) after normalizing the direction, checks the coefficients of (35) and the polynomial identity giving (37). |
| corners140.py | Repeats the 355 ordinary line checks and the earlier bound of 190790. |
| bivariate139.py | Rebuilds all 105621 coefficients of the modular table and checks 327 slices at fixed u and four at fixed v. |
| weighted_cross141.py | Finds modular witnesses for the 11 ordinary and 24 added orders. Recounts monomials using generators of the product ideal. |

The integer computations certify lower bounds on the orders. The nonzero residues at the given weights are separate upper witnesses for the endpoint form. They do not certify exact orders of the projected resultant. That resultant is used through its defining identity.

## Files and conventions

Each line of data/profiles141.txt contains 15 decimal digits followed by LF. Read the singleton weights in order 1 to 5, then the pair weights in order 12,13,14,15,23,24,25,34,35,45. The representatives use the ordering of Section 2 under all 120 permutations of the labels. The rows are sorted by these 15 digits. The unique all-even row is 000002222222220.

The entry at row i, column j of data/F139.json, both indexed from zero, is the coefficient of u^i v^j in F modulo 998244353. The table and bivariate139.py are inherited from v3.139. The source endpoint137.py provides the 26 tests. The ordinary local computations use corners140.py from v3.140. Complete expected logs are in results/.

## Cited archives

For the optional provenance check put GST_v3.119_distribution.zip, GST_v3.137_distribution.zip, GST_v3.139_distribution.zip and GST_v3.140_distribution.zip in a sibling directory named priors.

    python -B code/priors141.py ../priors

The expected output in results/priors141.log covers the four archive digests, 193 internal hashes, 202 bilingual displays, selected statements and 12 comparisons of six inherited files. The cited theorems are inputs to the proofs. Earlier archives are unnecessary for the ten regular checks.

## PDF reproduction

Use a new output directory outside this tree. The reference build used pdfTeX 1.40.26 with the package versions recorded in results/tex_build_A.log and results/tex_build_B.log. Each of two clean builds uses two passes under the fixed environment in code/rebuild.py.

    python -B code/rebuild.py ../build141
    python -B code/pdf_check.py ../build141

The distributed PDF includes storage metadata. Its digest differs from the TeX output digest. The record in results/pdf_check.json identifies both and stores text and RGB image digests for all 22 pages at 100 and 200 dpi. Strict mode requires both fresh builds to match the archived TeX digest. The following option permits a different binary digest only if both fresh builds agree and all extracted text and rendered pixels match.

    python -B code/pdf_check.py --visual ../build141

The reference renderer version is pinned. A different renderer may change the extracted text or pixels even for an identical PDF.
