# Generative Structural Theory v3.77

A Two-Thirds Degree Bound for Linear Congruences on Five Labels

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25326380

Theorem 1 includes equality in the degree condition of v3.76. Selecting pairs of total degree at least 4A out of 6A suffices. A sum of 4A−2 also suffices if every weight is positive and the omitted factors are squarefree. These are sufficient rules for choosing a test. Failure to reach either bound does not imply that the input has no solution.

The English manuscript is supplied as GST_v3.77_EN.pdf and paper.tex. PROOF_ja.md contains the Japanese proof. ZENODO.md has the deposit fields. REVIEW.md describes the clarifications in this release and retains ten checks for comparison with review record 91.

## Reproduction

The Python programs use Linux or WSL and Python 3.10 or later. Tests were run with Python 3.12, SymPy 1.14.0 and PyMuPDF 1.26.6 (MuPDF 1.26.11). Each entry point sets an address-space limit of 27,500,000,000 bytes or retains a lower existing limit. Run the commands sequentially from the extracted directory without Python optimization.

    set -e
    sha256sum -c SHA256SUMS.txt
    for name in check77 local77 graph77 path77; do
        python3 -B "code/$name.py" > "$name.local"
        cmp "$name.local" "results/$name.log"
    done
    python3 -B code/pdf_check.py
    PYTHONPATH=code python3 -B -c 'from weighted77 import best_pairs,degrees; a=(4,2,2,2,2); T=best_pairs(a); print(T, sum(degrees(a)[e] for e in T))'

The last command selects the six pairs avoiding label 1, with degree sum 48. This example specifies weights only.

## Exact tests in code/weighted77.py

Use weights in label order as a sequence or a dictionary with keys 1 through 5. The form dictionary b and the constant dictionary c must each have all ten increasing pairs (i,j) as keys. Supply exact rational constants. Their antisymmetric extensions are automatic. The constants must be supplied by the caller. In a chart preserving all ten degrees, supply rational polynomial expressions or univariate SymPy Poly objects in the module variable x. Nonzero constants are permitted for degree zero. Use trusted mathematical objects.

- validate(alpha,b,c) verifies the basic assumptions and returns normalized data. Each decision function calls validate. The caller need not run it separately.
- best_pairs(alpha) chooses a shortest prefix in decreasing order of degree that reaches 4A. Ties are resolved lexicographically. An explicit count returns that many pairs regardless of their degree sum. This routine uses degrees alone.
- linear_test(alpha,b,c,selected=None) returns (rank,s). The default selection comes from best_pairs. To use the further case of Theorem 1, supply the intended pairs explicitly. An invalid input or unsupported selection raises ValueError. With all polynomial coefficients retained the matrix has 8A+5+s(T) rows and 2A+5 columns. Rank 2A+5 gives s=None. Rank 2A+4 gives a dictionary of affine syzygy entries to homogenize to degrees 2α_i. A lower rank contradicts the hypotheses and raises ArithmeticError.
- wronskian_test(alpha,b,c) returns (g,a), with g the degree of the homogeneous gcd including the order at infinity. For g below A−2, a is None. At g=A−2, a is the affine solution to rehomogenize at degrees α_i. The routine checks all ten plane equations after reconstruction. Higher g contradicts the bound.
- The helper routines matrix, qforms and wronskians assume normalized data. check_selection checks only the selection rule. The two decision functions address the plane problem in the paper. For sextics their common input already includes a consistent choice of constants.

## What is checked

1. check77.py compares the cofactor calculation (10) and the plane equations at 20 regular points with first derivatives. It chooses the constants and derivatives to satisfy the identities at the point. It checks the normalized Jacobian on four-label conics of degrees 2 to 12 in all six permutations. Matrix assembly and low-level Wronskian calculations use artificial inputs outside the global hypotheses. Additional tests exercise the homogeneous gcd, selection rules and rejection paths.
2. local77.py checks product, contraction, determinant and degree identities in (11)–(15). Its local columns realize the two classes. The outside orders in (9) are assigned in these models. It tests 60 ordinary cases and 20 with a squarefree common-factor deletion, together with reversed assignments.
3. graph77.py uses only integer arithmetic. It enumerates isomorphism types by permuting labels, with vertices numbered 0 through 4 in this file. For equality it intersects the nonnegative orthant with the exact degree balance and incident bounds, requiring h<A and positive degrees on the omitted edges. This homogeneous relaxation is sufficient to force the path. To intersect a cone with a half-space, retain its nonnegative generators and balance each positive generator against each negative one. Every admissible combination decomposes into such balances and unused nonnegative contributions. For strict conditions already weakly imposed, the sum of the remaining generators detects simultaneous strict feasibility. The deficit-two case uses a homogenizing variable, then requires it to be positive. A separate check tests Proposition 6 on the sorted cone and by finite enumeration.
4. path77.py verifies the cancellations, quartic discriminant and exceptional square. Homogeneous pencils include infinity. For the final reduction modulo k² the examples use the degree inequality b>0, including choices outside the parity and path restrictions. Controls drop coprimality and satisfy the reduced identity.

No example supplies ten admissible global factors with a successful completion. These checks support the algebra and implementation. The proof does not depend on them. The case of six congruences alone for arbitrary squarefree sextics and the optimal degree bound remain open here.

## PDF evidence

The two archived logs in results record two pdfLaTeX passes in each of two initially empty directories. They include the source digest, commands, environment settings, exit codes, sizes and PDF digests. Shell escape is disabled. The diagram is drawn with TikZ and requires no external image conversion.

The two TeX outputs agree byte for byte. The PDF in this archive is the standalone copy retrieved after storage. Its file bytes differ from the TeX outputs. The extracted UTF-8 text and RGB pixels rendered at 100 dpi agree on all nine pages. The comparison record results/pdf_check.json retains the separate digests and shared page fingerprints.

For full reproduction use pdfTeX 1.40.26, LaTeX2e 2024-11-01 patch level 2, the packages in paper.tex and the embedded Type 1 fonts. Supply a new output directory for each run.

    python3 -B code/rebuild.py rebuild
    python3 -B code/pdf_check.py rebuild

The last command checks both new builds against their logs, compares their bytes with the recorded TeX digest and compares the pages with the distribution. Log paths can differ. Different package, renderer or font versions may affect output.
