# Generative Structural Theory v3.139

**Cubic Reconstruction and Endpoint Bounds for Five Binary Forms of Degree Nine**

Preprint · Koji Okino · SD Lab LLC · 25 December 2026 · DOI 10.5281/zenodo.25583365

The English paper and its LaTeX source, the Japanese proof in PROOF_ja.md and the metadata in ZENODO.md share the same version. GST_v3.139_EN.pdf is also provided separately. The results are conditional on the cited theorems. Realizability of the last signed order and existence of a length-three complex scale fiber remain open.

## Reproduce the checks

Use an empty extraction directory. Run the commands from its root. Install the pinned dependencies in an environment outside the extraction directory. The reference run used 64-bit CPython 3.12.16 on Linux. Checks require assertions and use -B to leave the archive tree unchanged.

    python -m pip install -r requirements.txt
    python -B code/manifest.py
    python -B code/replay.py --full

An optional argument to manifest.py is the original ZIP path, outside the extracted tree. All members except SHA256SUMS.txt have digests in that manifest. The full replay compares 13 complete logs in results, normalizing CRLF. Omit --full for the 11 standard checks. Use --supplement for the other two. On systems with RLIMIT_AS, limit.py caps each process at 27,500,000,000 bytes or the current lower limit. The reference run uses small batches. The largest arrays hold the transformed coefficients and field evaluations. The bivariate computation uses up to four workers. For a serial check run python -B code/bivariate139.py --jobs 1 separately.

## Standard checks

| Script | Scope |
| --- | --- |
| real139.py | Enumerate 165 primitive rows. Verify the selected invisible products, signs, leading comparisons, and exponent identities for (8)–(11) and (19)–(20). The script retains m for the position of M. The paper takes m = 1. |
| cubic139.py | Verify (9), the cleared polynomial identity for (15), the remainder system and (18). |
| unit139.py | Verify the cubic leading coefficients and polynomial identities underlying (24)–(27), before any cancellation of h in the scale algebra. |
| ratios139.py | Verify the relations for the three cubics and the affine identities in (28)–(30). |
| lambda139.py | Verify the slopes, (36) and the two signed relations in (38). |
| linear139.py | Verify the endpoint expressions and linear and square eliminations in (39)–(41). |
| axes139.py | Divide the three columns in the integer polynomial ring and evaluate 654 integer determinants for (44). |
| bivariate139.py | Rebuild the two-variable coefficient table from the 26 tests, 327 slices at fixed u and four more at fixed v. Check every coefficient. |
| minors139.py | Compute the two minors in (46) by modular interpolation. Check every degree in the recurrence, every stored coefficient and the gcd in (47). |
| documents.py | Compare bibliographic data, bilingual displays, theorem labels, the reproduction command and data digests. |
| pdf_check.py | Check the PDF, archived build logs, text and raster digests, hyperlinks and the entire command line on page 19. Exercise 12 negative controls, including trailing punctuation and non-ASCII hyphens. |

## Data and supplementary checks

The field is the prime field of order 998244353. Entries in both JSON files are least nonnegative residues. In data/F139.json the entry at zero-based indices i,j is the coefficient of u^i v^j in (43), with 323 rows and 327 columns. In data/minors139.json the rows are M_0 and M_212 in this order with powers of w increasing from 0 through 72584. No coefficient of the large resultant in (53) or (54) is required.

The supplementary check direct139.py uses homogeneous substitution and direct determinants at six further nodes. It shares the bivariate table and compares twelve values with the minor tables. The projective gcd degree 212 at w = 0 concerns the reduction modulo the prime. The check diagonal139.py tests diagonal division and simultaneous roots in small exact examples, including changes taking an off-diagonal point to infinity. The general argument is in Corollary 3.

## Additional reproducibility checks outside the replay

Run these commands from the same extraction directory. The second check requires a C++17 compiler. Place the executable outside the tree for the manifest check.

    python -B code/integer139.py
    g++ -O3 -std=c++17 code/cross139.cpp -o ../cross139
    ../cross139

The first check recomputes 32 determinants of the original 55 by 55 matrix over the integers at negative pairs outside the interpolation grids. It divides exactly by the full denominator of (43) and compares the residue of the quotient with the value of the stored table. The log in results/integer139.log lists u, v and the residue. These pointwise tests supplement the full table computation.

The second check starts from data/F139.json. It uses Horner translation with reversal, its own transform and polynomial division, and the recurrence (50). It evaluates on the group of 131072nd roots of unity. The Python calculation uses its translate by multiplication by 3. The two sets are disjoint since 3^131072 is 947794670 modulo 998244353. After inversion it checks both zero tails and compares all 145170 coefficients with data/minors139.json. See results/cross139.log. This separate implementation shares the bivariate input and recurrence with the Python computation. The 55-row derivation of F and the gcd check are part of the Python replay. No C++ binary is included.

## Predecessor archives and fresh PDF builds

    python -B code/priors139.py ../priors
    python -B code/rebuild.py ../fresh_build
    python -B code/pdf_check.py ../fresh_build

Place the four cited distribution ZIPs, named GST_v3.N_distribution.zip with N equal to 119, 129, 137 and 138, in the external priors directory for the first command. Their hashes, contents, paired displays, metadata, selected statements and inherited sources are checked. The optional log is results/priors139.log. The predecessor proofs are taken as inputs.

The build target must be new. Each of the two clean pdfLaTeX builds runs twice with a fixed date and no shell escape. The reference engine is pdfTeX 1.40.26. See the two logs for packages and fonts. The check compares the two new binaries to each other and to the recorded TeX output. The delivered PDF can have different metadata from that output. Its separate digest and all per-page digests are recorded in results/pdf_check.json. The two render resolutions are 100 and 200 dpi.

For another TeX environment, python -B code/pdf_check.py --visual ../fresh_build still requires matching text and pixels, and identical local builds. It reports a different TeX digest without claiming binary reproduction of the recorded build. The pinned renderer is required for pixel comparisons.
