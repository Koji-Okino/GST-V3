# GST v3.56 — Preprint

Koji Okino · SD Lab LLC · 16 December 2026 · DOI 10.5281/zenodo.25239782

Use Linux or WSL, Python 3.11+, SymPy 1.14.0 and mpmath 1.3.0. Run from the extraction root with assertions enabled. Both calculation scripts cap address space at 27,500,000,000 bytes. Run sequentially.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > local.log
    diff -u results/run.log local.log
    python3 -B code/interior.py > local-interior.log
    diff -u results/interior.log local-interior.log

To regenerate the four CSV files in a fresh extraction, use --write with each script and repeat the manifest check. The algebra checks Gaussian division, the model ODE, the inverse ODE and the endpoint identities through order four. In polynomials.csv ** denotes exponentiation. In levels.csv errorj is the numerical solution minus the approximation through order j. The routines for F and its coefficients come from the v3.55 package. The interior calculation uses a separate scalar equation with the same quadrature. No numerical interval certification is claimed.

The signed error at order four equals full_minus_model + model_minus_order4 in results/decomposition.csv. The first term compares the full root with the nearby solution of g_N(Y)=t. For (3), the substitution u=v² gives g_0(x)=sqrt(pi*x) exp(-x) erfi(sqrt(x)). The identity u/(1-u)=1/(1-u)-1 then gives g_k=x(g_(k-1)-1)/(k-1/2). We solve at 95 digits to allow for cancellation. The two full-root calculations determine the comparison precision. The last two columns give S4-S2 and Y-S2. All 12 cases satisfy |Y-S4| < |Y-S2|.

Build paper.tex twice in a clean directory with TeX Live.

    export SOURCE_DATE_EPOCH=1797379200 FORCE_SOURCE_DATE=1
    pdflatex -halt-on-error -jobname=GST_v3.56_EN paper.tex
    pdflatex -halt-on-error -jobname=GST_v3.56_EN paper.tex

Compare the archived PDF and a separately built copy using PyMuPDF 1.26.6.

    python3 code/pdf_check.py GST_v3.56_EN.pdf BUILD.pdf

The first digest in results/pdf_check.json identifies the distributed Library PDF and the second the clean build. Library provenance metadata changes the bytes. All six pages have equal text and RGB hashes at 100 dpi. LOCAL_TEX denotes the local font map directory.
