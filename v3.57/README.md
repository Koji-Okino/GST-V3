# GST v3.57 — Exact Matches and Optimal Truncation at Every Order

Koji Okino · SD Lab LLC · 16 December 2026 · Preprint · DOI 10.5281/zenodo.25258600

The English paper is GST_v3.57_EN.pdf. The source is paper.tex. PROOF_ja.md gives the proof in Japanese. ZENODO.md contains the registration text. REVIEW.md maps ten checks to the arguments and computations.

## Reproduce the numerical results

Use Linux or WSL with Python 3.11 or later, mpmath 1.3.0 and SymPy 1.14.0. The reference run used Python 3.12.16. Run the commands from the extraction root, in order, with assertions enabled. Each mathematical script limits its address space to 27,500,000,000 bytes or a lower existing limit.

    set -e
    sha256sum -c SHA256SUMS.txt
    for test in bounds identity roots direct
    do
        python3 -B "code/$test.py" > "$test.local"
        diff -u "results/$test.log" "$test.local"
    done

The manifest covers every file except itself. The checks use the following methods.

- bounds.py uses rational arithmetic for the constants in Sections 2 and 4 after the analytic estimates.
- identity.py checks the derivative symbolically. It compares direct binomial extraction with a three-term recurrence and checks the convolution through degree 32.
- roots.py uses the coefficient formula in [1, Section 1] and the real inverse integral in [2, (1)]. The substitution v = 1 − t² on the first part gives X = U + ptX(1 − X), with U = (1 − t)/2. Integrating X in p by parts gives the logarithms in psi. The part v ≥ 1 contributes 2 log(1 + exp(−x)). Results at 40 and 58 decimal digits are compared before rounding. The script then checks the exact CSV bytes. To regenerate results/roots.csv in a disposable copy, run python3 -B code/roots.py --write.
- direct.py recomputes the coefficients from (3) and maximizes the original integrand at each quadrature node. For 0 < a < 1/2, symmetry allows 0 ≤ u ≤ 1/2. The stationarity function g in the code has increasing derivative and opposite signs at 0 and a, so its unique root gives the maximum. Gauss–Legendre quadrature on [0, 1/2] with reflection uses 144 and 192 nodes at 46 decimal digits. The outer Newton iteration starts at n + t − 1/8 for t = 1/2 and 1. The CSV is used only for comparison.

The nine rows of results/roots.csv contain 18 distinct locations, w_0 through w_8 and z_1 through z_9. NA marks the missing z_0. The zero used to test the lower bound for w_0 in roots.py is a sentinel. The direct calculation checks all 16 significant digits in the CSV format, which suppresses trailing zeros. Differences between runs are empirical and do not certify error bounds. The all-order results follow from the proofs.

## Rebuild and compare the PDF

Use pdfLaTeX with the fonts and packages in paper.tex and PyMuPDF 1.26.6. The reference build used pdfTeX 1.40.26. Starting from the extraction root, build in a separate empty directory.

    build_dir=$(mktemp -d)
    cp paper.tex "$build_dir/"
    (
        cd "$build_dir"
        export SOURCE_DATE_EPOCH=1797379200 FORCE_SOURCE_DATE=1 TZ=UTC
        pdflatex -halt-on-error -jobname=GST_v3.57_EN paper.tex
        pdflatex -halt-on-error -jobname=GST_v3.57_EN paper.tex
    )
    python3 -B code/pdf_check.py GST_v3.57_EN.pdf "$build_dir/GST_v3.57_EN.pdf"

The two reference builds agree byte for byte. The distributed PDF includes additional provenance metadata. The first SHA-256 in results/pdf_check.json covers that file and the second covers the clean build. The script compares extracted text and 100 dpi RGB pixels on all six pages. LOCAL_TEX in results/tex_build.log denotes the local font map directory. Font and rendering software versions can affect exact reproduction.
