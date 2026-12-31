# GST v3.58 — Interpolation Reversals at Order Two and Every Order from Nine Onward

Koji Okino · SD Lab LLC · 17 December 2026 · Preprint · DOI 10.5281/zenodo.25258637

Start with `GST_v3.58_EN.pdf`. The figure on page 2 shows the signed location of the third intersection. Page 8 gives bounds at the first fourteen orders. The archive includes the source `paper.tex`, a Japanese proof in `PROOF_ja.md`, five verification programs in `code/`, their outputs in `results/` and the registration text in `ZENODO.md`.

The sign convention is \(H_N=C_N-X_N\). A positive value places the exact match to the left of its linear interpolation. A negative \(\theta_N\) locates the third intersection of the extended line with the normalized remainder in the positive x half-line. We use \(X_N\) only on \([0,1]\).

## Reproduce the mathematical checks

Run from the extraction root on Linux or WSL, with Python assertions enabled. Reference versions are Python 3.12.16, python-flint 0.9.0 with FLINT 3.6.0, SymPy 1.14.0, mpmath 1.3.0 and PyMuPDF 1.26.6. The scripts limit address space to 27,500,000,000 bytes or a lower existing limit. Run them sequentially. Set up a separate environment if needed.

    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0 PyMuPDF==1.26.6

The manifest covers every distributed file except itself. Each successful comparison is silent. The numerical comparison writes a separate log to standard error.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/tail.py > tail.local
    cmp results/tail.log tail.local
    python3 -B code/certify.py > finite.local
    cmp results/finite.csv finite.local
    python3 -B code/borel.py finite.local > borel.local
    cmp results/borel.log borel.local
    python3 -B code/locations.py --check finite.local > locations.local 2> locations_check.local
    cmp results/locations.csv locations.local
    cmp results/locations_check.log locations_check.local

## What each result means

1. **Rational bounds.** `tail.py` works in rational polynomial rings. It constructs both approximations in Section 4 and bounds the coefficient sum of each residual. It tests all six inequalities on \(0<h\le1/50\), including the opposite gap endpoint in the chord comparison. In `tail.log` each `floor7` entry is the floor of \(10^7\) times the quantity. The last three columns give lower bounds before subtracting the stated margins. Sections 3–5 use these inequalities for every \(N\ge50\).

2. **Finite part of the proof.** `certify.py` uses 192-bit Arb balls. It encloses 50 coefficients and computes the upper half of each sampling circle by validated integration, including its two real endpoints. Complex conjugation supplies the other half. There are 1,109 integrated values across 49 orders. The series error in (7) is added separately to each evaluation through derivative three. Interval Horner evaluation covers the entire chord using 64 closed subintervals per order. If a midpoint sign is inconclusive during bisection the program keeps the last pair of strictly signed endpoints. All comparisons are then checked on enclosures. The last assertions compare adjacent orders and join the bounds at 49 and 50. All 3,136 subintervals satisfy the bound on the third derivative in Section 6.

   In `finite.csv`, `L` is the number of roots of unity. An entry \(f\) in a `floorj` column gives the strict enclosure \(f<\text{value}<f+10^{-j}\), including for negative values. The two z columns refer to \(z_N,z_{N+1}\). The H columns give derivatives with respect to t at 0 and 1. The theta column locates the third intersection relative to the chord length, while `NA` in the tau column means there is no interior reversal.

3. **Full positive axis.** `borel.py` reads the certified endpoint bounds, widening them symmetrically by one unit in their last place. Its default input is `results/finite.csv`. The script encloses the first 32 contributions and the omitted tail on subintervals of \([1,8]\). Each line of `borel.log` gives N, the number of intervals and the outcomes from left to right. The signs `+` and `-` apply to the value on a closed interval. `D` and `I` mean strict decrease and increase of \(E(y)/y^N\), certified using one-sided derivative bounds in the interior. The 29 rows cover 1,027 intervals. The program also checks the bound for \(y\ge8\) and the rational starting value for \(N\ge30\).

4. **Supplementary numerical check.** `locations.py` evaluates the real inverse integral and its derivative using Gauss–Legendre quadrature over three panels. It solves for the endpoints by Newton iteration and divides out both trivial zeros before locating a reversal. The two runs use 64 and 78 decimal digits with 80 and 104 nodes per panel. The script checks agreement to absolute tolerance \(10^{-20}\) before formatting to 16 significant digits. The twenty rows of `locations.csv` include order 64. These estimates are empirical. The proof relies on the first three programs and the analytic arguments in the paper.

## Comparing numerical estimates before and after rounding

The optional `--check` argument names the certified CSV. Both quadrature runs finish before the script reads that file. The comparison uses the stored 78-digit estimates and exact rational endpoints. It repeats the comparison after rounding the estimates to the 16 significant digits shown in `locations.csv`. Only the first comparison tests strict inclusion for every entry.

The files have 19 orders in common, namely 1 through 16, 20, 24 and 32. For each order compare both endpoints and both endpoint slopes. Include the reversal fraction at the 12 orders where it exists. These give \(19\times4+12=88\) comparisons. The scaled fraction \(N\tau_N\) and order 64 are excluded.

All 88 unformatted estimates lie strictly inside their corresponding open intervals. In the printed CSV, 83 entries lie strictly inside and five equal an endpoint. The following table identifies those five entries.

| Exact match | Order and field in `locations.csv` | Rounded value | Bound |
| --- | --- | --- | --- |
| \(z_8\) | 7, `z_next` and 8, `z_N` | 7.8390533360856 | Upper |
| \(z_{12}\) | 11, `z_next` and 12, `z_N` | 11.8351885870571 | Lower |
| \(z_{20}\) | 20, `z_N` | 19.8343281220342 | Lower |

The decimal format accounts for each equality. The strict enclosures in `finite.csv` refer to the mathematical quantities. Use `results/locations_check.log` to check the counts and fields. These numerical comparisons provide supplementary evidence only.

## Precision check

A second run at 224 bits gave the same decimal enclosures and sign sequences. To repeat it without changing the distributed source, use the following commands after the reference run.

    check_dir=$(mktemp -d)
    cp code/borel.py "$check_dir/"
    sed 's/ctx.prec = 192/ctx.prec = 224/' code/certify.py > "$check_dir/certify.py"
    python3 -B "$check_dir/certify.py" > "$check_dir/finite.csv"
    cmp results/finite.csv "$check_dir/finite.csv"
    python3 -B "$check_dir/borel.py" "$check_dir/finite.csv" > "$check_dir/borel.log"
    cmp results/borel.log "$check_dir/borel.log"

## Rebuild the paper

Use pdfLaTeX with the packages and fonts in `paper.tex`. The reference build used pdfTeX 1.40.26. Build in an empty directory.

    build_dir=$(mktemp -d)
    cp paper.tex "$build_dir/"
    (
        cd "$build_dir"
        export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
        pdflatex -halt-on-error -jobname=GST_v3.58_EN paper.tex
        pdflatex -halt-on-error -jobname=GST_v3.58_EN paper.tex
    )
    python3 -B code/pdf_check.py GST_v3.58_EN.pdf "$build_dir/GST_v3.58_EN.pdf"

The two clean reference builds agree byte for byte. The distributed PDF contains additional C2PA metadata. `results/pdf_check.json` gives the SHA-256 of the distributed PDF first and the clean build second. The comparison covers extracted text and 100 dpi RGB pixels on all ten pages. `LOCAL_TEX` in `results/tex_build.log` denotes the local TeX directory. The page digests use PyMuPDF 1.26.6 and MuPDF 1.26.11. Font, TeX and rendering library versions can affect exact reproduction. For other versions, compare the two PDFs with the same installation before comparing the JSON digests.
