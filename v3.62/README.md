# GST v3.62 — How Often Can a Triple Match Reach Zero Weight?

Koji Okino · SD Lab LLC · Preprint · 17 December 2026 · DOI 10.5281/zenodo.25295966

Start with `GST_v3.62_EN.pdf`. The source is `paper.tex`. The Japanese proof in `PROOF_ja.md` gives further details of the divided differences and limiting distributions. `ZENODO.md` contains the deposit text and `REVIEW.md` lists ten questions for review.

## What the results cover

For gap d, the weights on terms j − d and j can vary independently over the nonnegative reals. All other terms through j have weight one. At j = J_d − 1 there is a unique earlier weight a_d that gives a triple match for a suitable last weight. At j = J_d the triple match disappears.

Theorem 3 bounds the number of exact zeros of a_d and also counts sufficiently small weights. It allows infinitely many exceptional gaps. Theorem 4 is a limiting distribution for blocks sampled by their starting gap. The integer constraint on second differences applies to the limiting variables. Theorem 5 describes the first open interval of last weights giving three simple matches with the earlier weight set to zero.

Theorem 6 concerns exactly the first 100,000 gaps. The least critical weight in this range lies strictly between 3.16005462 × 10⁻¹⁴ and 3.16005464 × 10⁻¹⁴. It occurs only at gap 95,352. The corresponding last order is 1,286,216,154 and the next order is 1,286,216,155. The general question of exact equality remains open.

## Reading the CSV

`results/thresholds.csv` is an ASCII integer table with one header row. Keep the two point codes as exact integers. Importing them as ordinary spreadsheet numbers can change the final digits.

| Column | Meaning |
|---|---|
| gap | d from 1 through 100,000 |
| first_j | Proposed J_d |
| last_i_before | Earlier position J_d − 1 − d |
| first_i | Earlier position J_d − d |
| k_before | Test point at j = J_d − 1 |
| k_first | Test point at j = J_d |

For gaps 1 to 4 the last two entries are NA. Section 3 of GST v3.61 gives the four thresholds and the strict margins used here. For each remaining gap and each order, set p = j − 1/2 and x = p + √p (1 + 3k/2⁶¹). At the preceding order the checker requires V < U and bounds the maximum from above. At the proposed threshold only the lower bound is needed. Persistence from GST v3.61 converts these inequalities into exact thresholds.

There are 199,992 ordinary tests. The extra point in Section 6 uses 2¹¹⁰ in place of 2⁶¹. Its numerator parameter k is stored in the two Python programs that use this point. Together the 199,993 tests establish strict margins on both sides, including the two-sided bound on the minimum. The proof relies on the analytic error bounds and the interval arithmetic implementation.

## Reproducing the certificates

Use a Linux or WSL shell in the extraction directory. The reference runs used Python 3.12.16 with python-flint 0.9.0 (FLINT 3.6.0) and PyMuPDF 1.26.6 (MuPDF 1.26.11). Run the commands sequentially with assertions enabled. The calculation programs limit their address space to 27,500,000,000 bytes or the lower existing limit. The manifest covers every archive member except itself.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    python3 -B code/check.py 192 > check192.local
    python3 -B code/check.py 256 > check256.local
    cmp check192.local check256.local
    cmp check192.local results/check.log
    python3 -B code/scale.py 192 > scale192.local
    python3 -B code/scale.py 256 > scale256.local
    cmp scale192.local scale256.local
    cmp scale192.local results/scale.log
    python3 -B code/shift.py 192 > shift.local
    cmp shift.local results/shift.log
    python3 -B code/record.py 192 > record192.local
    python3 -B code/record.py 256 > record256.local
    cmp record192.local record256.local
    cmp record192.local results/record.log

`check.py` treats all entries as proposals and verifies the inequalities with balls of real numbers. Its summary is printed only after all assertions succeed. `shift.py` excludes each proposal shifted by one order in either direction. It checks the sign at the shared order that would contradict the shifted proposal. It uses the same bounds as the main checker. Both sets of 99,996 alternatives were excluded.

`record.py` checks the record point by validated integration of exp(t − x + p log(x/t)) from c to x, adding the propagated interval for g(c). It evaluates 1/(p − d)_d by log gamma differences. This calculation shares the initial bound, comparison inequalities, test point and arithmetic library with the polynomial calculation.

The four supplementary probes in code/scale.py use denominator 2¹¹⁰ and are separate from the 199,993 tests for Theorem 6. At both orders they require V < U. Subtract the upper bound at the earlier order from the lower bound at the later order for the lower endpoint, and reverse the bound choices for the upper endpoint. Divide by λ_d to enclose X_d + Y_d.

The checker also tests that 1250 (2i − 1)³ ε_(p−d) encloses one. This checks the exponent even if a change in the error allowance would leave all threshold decisions unchanged.

## Regenerating the candidates

The search is optional. The reference system used g++ 14.2.0 on x86-64 Linux with extended precision long double. The code extrapolates the order from the preceding two rows and adjusts it one step at a time. It uses the smaller target offset for gap 95,352. On this system the regenerated CSV matched the supplied CSV byte for byte. On other systems rounding can change the point codes. The checker accepts a second argument specifying a candidate CSV.

    g++ -std=c++17 -O2 -Wall -Wextra code/search.cpp -o search.local
    ./search.local > regenerated.csv
    cmp results/thresholds.csv regenerated.csv
    python3 -B code/check.py 192 regenerated.csv

## Rebuilding the English paper

The reference build used pdfTeX 1.40.26 with TeX Live 2025/dev (Debian). The paper uses the Pazo, Helvetica and Courier packages, TikZ and the packages in the preamble. Two fresh directories gave identical output. `results/tex_build.log` records the second pass with the local font tree abbreviated as LOCAL_TEX.

    mkdir -p rebuild
    cp paper.tex rebuild/
    (
        cd rebuild
        export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
        for pass in 1 2
        do
            pdflatex -interaction=nonstopmode -halt-on-error -jobname=GST_v3.62_EN paper.tex
        done
    )
    python3 -B code/pdf_check.py GST_v3.62_EN.pdf rebuild/GST_v3.62_EN.pdf > pdf.local
    cmp pdf.local results/pdf_check.json

The distributed PDF includes provenance data added during storage. The JSON records the file hashes in distribution and build order, then hashes of the extracted text and 100 dpi RGB samples of each page. These two page checks agreed on all nine pages in the reference environment. Other fonts, engines or builds can change the hashes.
