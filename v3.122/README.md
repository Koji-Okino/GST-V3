# Generative Structural Theory v3.122

**Final distribution** · 23 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25530241

The English paper is GST_v3.122_EN.pdf and its source is paper.tex. PROOF_ja.md gives the Japanese proof. Both versions contain six sections, seven theorems and 74 numbered displays. ZENODO.md contains the registration fields. REVIEW.md records the scope of the checks and the changes following preparation record 137.

## Scope of the results

* The three coefficients of a scale quadratic give necessary conditions of degrees 7, 8, 9 in the projective direction with u and v fixed **only for length three**. The quadratic itself vanishes on every fiber. The two degree-18 tests of v3.121 still apply to all nonempty fibers. The global length-three possibility is open.
* The upper bounds are 45,642 for the full complex length, 22,821 for the reflection quotient and 15,287 for a fixed member of the pencil. The height 70,204,690 bounds a separating integer combination of six anti-invariants. This is an existence argument.
* For exactly three double quadratic splits, six words remain in the chosen representatives. They are listed in data/remaining122.json. This work does not decide existence for any word. In particular the general lower bound on distinct split roots remains sixteen.

## Reproduce the checks

Extract to a fresh directory and run the following commands there, sequentially with assertions enabled. The archived environment uses Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5, PyMuPDF 1.26.6 and MuPDF 1.26.11. The operating system for these checks supports RLIMIT_AS. The overall memory ceiling is 27,500,000,000 bytes. The per-process limit in limit.py does not on its own enforce a combined limit. The mathematical checks run offline without an optimization solver.

    python3 -B code/manifest.py ../GST_v3.122_distribution.zip
    python3 -B code/replay.py
    python3 -B code/neg122.py
    python3 -B code/negweights122.py
    python3 -B code/rebuild.py ../build122_new
    python3 -B code/pdf_check.py ../build122_new

The manifest covers every file except itself. Supplying the archive also checks the file list, CRCs and uncompressed bytes. The 21 standard jobs require output agreement after line-ending normalization. They include the 19 existing tests and two further calculations, arc122.py and weights122.py. Rendering checks require the recorded PyMuPDF and MuPDF versions. The two negative-control programs run separately. To verify all 25 inherited members against GST_v3.121_distribution.zip, pass the directory containing that archive as the optional argument to replay.py. Without that argument sources122.py uses data/sources.sha256. The previous archive digest is aab04a8fb6468ea955edc57397339b669cea5611f3830602f1e02ab17f5d0146.

The paper uses the previously established theorems identified in its references. The inherited programs are used for specific computations. This package does not reprove all earlier results. The legacy coefficient table scale.tsv is included for scale119.py. None of the reproduction commands rewrites the archive.

## Theorem 1, Theorem 2 and the corollary

* matrix120.py reconstructs the five original rows by monic remainders. cubics122.py computes the two quotients. In that file H denotes their difference D. Away from the endpoint hyperplane Q is corrected by a multiple of the endpoint relation times the square of t times t minus one, i.e. the multiplier is t²(t−1). The auxiliary extension makes both cubic coefficients equal identically. It preserves endpoint evaluations and agrees on the hyperplane. The code checks the three maximal minors, their syzygy, weights, the special constant terms, and both rational examples modulo 101.
* common122.py handles K₀ zero with nonzero leading coefficient. The three minor rows in the smaller array are indexed using the list of four rows 1, 2, 3, 6 of (5). One row differs by a global sign, which preserves the determinantal ideal. The basis computation uses the equation qz = 1.
* zero122.py treats the simultaneous zero case. It directly computes the two integer resultants, their rational gcd up to a scalar, the reflected unit ideal and four exceptional univariate gcds. No finite-field sample is used for this exclusion.

## Theorems 3 to 5

boundary121.py reconstructs the earlier residual surfaces. cuts122.py imports the same polynomial graph and cubic rows. Derivatives precede restriction to a center. The kernel vector is computed by exact linear elimination and made primitive by removing the common polynomial gcd. The rational plane section retains only simple resultant roots outside the listed exceptional divisors. The finite-field test uses 8191 and descending coefficient lists in POINTS. It checks the three equations, every required unit and the full Jacobian on each entire squarefree parameter algebra. The second calculation in arc122.py uses degree112.py and the POINTS lists. It obtains the kernel by Cramer minors and takes the coefficient of degree two on a line to check the Hessian calculation. Both methods use the same finite-field input. There is no third-cut deduction on V3. The local cycle argument, the lifting to characteristic zero and the simultaneous choice of general cuts are in Section 3.

count122.py verifies the weighted subtractions, even rank bounds, primitive pairs, trial division, the integer box inequality and the inverse substitution after (46). The proof using six independent directions works over complex hyperplanes. It does not require the defining coefficients of the hyperplanes to reduce modulo the chosen prime.

## Theorems 6 and 7

double119.py and four120.py replay the earlier exclusions. three121.py and crosscheck121.py reconstruct the initial list of eighteen, the second by testing all 1,095,600 complete signed insertions. The three files for v3.122 are cyclic122.json, values122.json and remaining122.json in data/.

Each cyclic record stores the row number, word, doubled letters and leaves. Each value record inserts the two poles before its leaves. Each leaf stores a mask and a list of pairs [row index, multiplier]. Indices start at zero in the concatenation of strict, weak and equality rows. Nonzero inequality weights must be positive. Each certificate has gcd one and a strictly positive contribution. A discarded choice is coded by −1. It omits the dependent bounds but retains every unconditional condition. Coverage refers to discrete labels. The closed regions in the proof can overlap.

1. cyclic122.py builds three pair systems with the inherited routine three121.refined. Rotate the three poles in word order. Repeat occurrences of simple letters in distinct slots. The first coordinate uses the common finite marks in the original order, the absent quadratic sums in alphabetic order and finally the degree-nine sum. The second coordinate uses the same labels, with the third pole fixed at −1. Translate all other labels by −1, −2 or −9 according to type. Within each group concatenate the three systems. Append the reduced products to the weak rows in absent-letter order, choosing lower before upper endpoints in each chart. crosscyclic122.py reconstructs the pair systems with crosscheck121.system and reduces the combined cubic terms at the end.
2. values122.py uses the corresponding two-coordinate system with the chosen poles. In each chart sort the distinct negative linear forms and degree-zero equalities lexicographically by coefficient tuple. Flatten products with the first coordinate outermost. Include the base inequalities and equalities of Section 5. Add strict tests for two forced same-sign roots in contrast order, with the product test followed by visible marks in word order. For every selected weak sign, append the products with all opposite bounds and then the value rows. Contrast order is the lexicographic order of the primitive five-tuples. The independent row construction in crossvalues122.py starts with four120.pair_system and computes the signs of the monic values by tracking the invisible factors. example122.py checks the strict row at index 434 and its weight 6870.
3. weights122.py starts with the eighteen orders and builds all three chart pairs and the two-coordinate tests using only the Python standard library. It reconstructs the rows in the order required by the archived indices. It checks the weights, strict signs, mask coverage, use of triple products, the example and the final six entries. It does not import the other checkers.
4. documents.py matches all numbered displays, checks the bibliographic fields and compares the 7, 5 and 6 entries in the three order tables. Matching displays do not by themselves prove equivalence of every sentence in two languages.

## Integrity and rendering

The 28 controls in neg122.py and the eight additional controls in negweights122.py operate on a temporary copy and expect particular assertions. They cover weights, repeated indices, sign and interval masks, omitted leaves, a shared display, the final list, metadata, three logs and both modular coordinate tables. The original and restored inputs are checked separately. Do not edit the extracted files while this runs.

Use a new build directory each time. Two independent two-pass builds use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian), a fixed date and disabled shell escape. The distributed PDF was read back after storage. Its binary digest differs from the typeset source PDF. The per-page records in results/pdf_check.json compare the extracted text and all RGB pixels at 100 and 200 dpi on 28 pages plus the build hashes. A different TeX installation can use the following command.

    python3 -B code/pdf_check.py --visual ../build122_new

This still requires byte agreement between the two new builds and text and pixel agreement with the distributed PDF. It reports any difference from the archived build digest. The verification commands do not need the maintainer option --record.
