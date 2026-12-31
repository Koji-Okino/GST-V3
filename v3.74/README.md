# Generative Structural Theory v3.74

One Global Rank Test for Degree-Thirty Completion

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25325991

After the constant test, the rank of a single 24-by-6 matrix decides completion. Section 2 proves the quartic bound. Section 3 explains why it forces every nonzero quadratic solution to satisfy all factor conditions. No degree-thirty example is asserted.

The English preprint is supplied as GST_v3.74_EN.pdf and paper.tex. PROOF_ja.md contains the Japanese proof. ZENODO.md lists the deposit fields and REVIEW.md gives a verification checklist.

## Reproduce the exact checks

Use Linux or WSL with Python 3.10 or later and SymPy 1.14.0. The Python entry points limit their address space to 27,500,000,000 bytes or a lower existing limit. Run the commands sequentially from the extracted directory, without Python optimization.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log
    PYTHONPATH=code python3 -B -c 'from rank74 import E, x, decide; print(decide({e: (x+i)**6 for i,e in enumerate(E,1)}))'

The example returns ('constants', None).

## Decision procedure

Pass rank74.decide a dictionary keyed by all ten pairs (i,j) with 1 <= i < j <= 5. Use polynomials in rank74.x with exact rational coefficients in a chart preserving all ten sextic degrees. Use integers or SymPy Rational values. SymPy can silently convert floating-point coefficients to rationals. Missing or extra keys, wrong degrees and noncoprime inputs raise ValueError.

The routine calls base71.solve_constants and builds M using rank73.scaled and rank73.system at pivot (1,2). It computes no local Hankel ranks. The files base71.py, local72.py and rank73.py are identical to those in the v3.73 distribution.

| Output | Meaning |
| --- | --- |
| ('constants', None) | The constant test failed. |
| ('global', 6) | The global kernel is zero. |
| ('completion', 5) | The kernel is one-dimensional. Every nonzero vector yields a completion. |

The helper rank74.classify assumes a matrix constructed after successful input and constant checks. It raises ArithmeticError for rank below five. A synthetic matrix of rank five tests the branch alone.

To recover a tuple after acceptance, the following Python statements use the original input dictionary data. The first three coordinates of the kernel vector give u in ascending degree order, and the last three give v. The resulting f represents the five forms in the chosen chart, to be homogenized to degree thirty.

    from base71 import E, V, pol, prod, recover, solve_constants
    from rank73 import scaled, system
    b = {e: pol(data[e]) for e in E}
    c = solve_constants(b)
    Q = scaled(b, c)
    M = system(b, Q, (1, 2))
    a = recover(b, c, M.nullspace()[0])
    f = {1: pol(0)}
    for j in range(2, 6):
        f[j] = Q[1, j] * prod(a[k] for k in V if k not in (1, j))

## Verification scope

The exact computations in code/check.py cover the four extremal ratios, all ten gradients, centered directions and the 34-by-34 determinant in Section 5. They check the equality example for s in {1,2,3,6} before and after inserting a common factor, the weighted degree identities and additivity. Theorem 1 is independent of the determinant computation.

The 144 matrix entries are compared with direct remainders from the cancelled pivot formulas of local72.py. This test uses unit constants and sextics with repeated roots. Those constants do not satisfy (1). The test input for the full decision procedure fails the constant test. Ranks five and six are tested on synthetic matrices. The positive decision and reconstruction have no end-to-end sextic example here.

## PDF evidence

The two build directories were created empty. Each received the same paper.tex and ran two pdfLaTeX passes with the same job name and fixed date. Both final outputs were compared byte for byte. Each log includes the commands, source SHA-256, exit status and PDF digest for each pass, followed by the final byte count and digest.

| File | What it records |
| --- | --- |
| results/tex_build_A.log | Both passes of build A |
| results/tex_build_B.log | Both passes of build B |
| results/pdf_check.json | Separate digests for the source, distributed PDF, both logs and both TeX outputs, plus shared page fingerprints |
| SHA256SUMS.txt | All files in this distribution except the manifest itself |

The PDF retrieved after storage is the copy in this archive. Its file digest differs from that of the TeX outputs. The extracted UTF-8 text and RGB pixels at 100 dpi agree on all six pages across all three copies. The distribution contains one English PDF. Use the builds below to regenerate the two TeX outputs.

With PyMuPDF 1.26.6 (MuPDF 1.26.11), check the distributed PDF, source and archived logs against the comparison record.

    python3 -B code/pdf_check.py

For a full reproduction use pdfTeX 1.40.26, LaTeX2e 2024-11-01 patch level 2, the packages listed in paper.tex, and the embedded URW Type 1 fonts. Choose a new directory name for each run.

    python3 -B code/rebuild.py rebuild
    python3 -B code/pdf_check.py rebuild

The second command checks both new PDF files against their logs, compares their bytes, verifies the archived TeX digest and compares each page with the distributed copy. Log paths can vary by installation. TeX packages and font versions can affect the output. Shell escape is disabled and the paper uses no external figure conversion.
