# GST v3.61 — When Triple Matches Disappear and Never Return

Koji Okino · SD Lab LLC · 17 December 2026 · Final preprint · DOI 10.5281/zenodo.25258715

Read `GST_v3.61_EN.pdf` for the English paper. The archive includes the source `paper.tex`, the Japanese proof `PROOF_ja.md`, registration text in `ZENODO.md`, and the ten-item checklist in `REVIEW.md`.

## Reading the results

A gap d separates the two variable weights at i = j − d and j. The sum ends at j. All remaining terms have weight one. At each gap, J_d is the first order with M greater than one. From this order onward a triple match is impossible and setting the earlier weight to zero still permits three simple matches. For example, gap 1 has its last possible triple match at positions (6, 7) and its first order without a triple match at (7, 8).

The programs take integer candidates as inputs. The inequalities they check, together with the comparisons in Sections 1–4, certify the results. No numerical search is required to reproduce the certificates. Keep assertions enabled.

### Orders 2 through 50

Each row of [results/finite.csv](results/finite.csv) gives the number D_j of gaps past their thresholds. For the next gap D_j + 1, [code/finite.py](code/finite.py) brackets a stationary point below level one. Section 1 makes it the global maximum. When D_j is positive, the program also evaluates the slope at one point for gap D_j to prove that the maximum exceeds one. By the ordering of gaps in Section 3, the 49 bounds below one and the 43 witnesses above one suffice.

| Column | Meaning |
| --- | --- |
| j, D_j | Order and number of gaps with M greater than one |
| q_center_1e11 | Divide by 10¹¹ and add and subtract 2 × 10⁻¹¹ for the stationary point bracket at gap D_j + 1 |
| M_next_floor8 | Strict lower endpoint for the maximum at gap D_j + 1 |
| witness_1e4 | Divide by 10⁴ for the test point at gap D_j, or zero when D_j = 0 |
| A_witness_floor8 | Strict lower endpoint for A at that point, or NA when D_j = 0 |

Add 10⁻⁸ to either decimal lower endpoint for a strict upper bound on the same quantity. At order eight, for example, 1.15147742 bounds A at 14.5735 from below. The value 0.22183440 in that row concerns the maximum for gap two.

### Gaps 1 through 1,000

In [results/thresholds.csv](results/thresholds.csv), `gap` is d and `first_j` is J_d. The earlier positions at orders J_d − 1 and J_d are `last_i_before` and `first_i`. The first four thresholds come from the finite calculation. Their final two columns are NA.

For gaps 5 through 1,000, [code/orders.py](code/orders.py) tests the orders immediately before and at each proposed threshold. The columns `k_before` and `k_first` encode the corresponding test points as u = 1 + 3k/2⁶¹ and x = p + u√p with p = j − 1/2. Read the large k values as integers without rounding. An additional test at (j, d) = (51, 4) connects the finite table to Lemma 2. Test 1 proves M > 1 at the proposed order and at the bridge. Test 2 proves M < 1 at the preceding order for each gap from 5 to 1,000. The program checks 1,993 points in total. The proof uses a degree-120 polynomial and bounds both its residual and the error in its initial value.

The asymptotic formulas in Sections 5–7 describe growth. At gap 1,000 the leading term alone gives about 72,382, while the certified threshold is 346,838. The last two rows give a spacing of 346,838 − 346,234 = 604, about 4.18 times 999/log(999). All logarithms are natural. The possibility of exact equality M = 1 at the preceding order for a gap above 1,000 remains open.

## Reproduce the calculations

Run sequentially in the extraction directory on Linux or WSL. Each Python program caps its address space at 27,500,000,000 bytes or the lower existing limit. The reference environment used Python 3.12.16, python-flint 0.9.0 with FLINT 3.6.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    python3 -B code/finite.py 256 > finite256.local
    python3 -B code/finite.py 288 > finite288.local
    cmp finite256.local finite288.local
    cmp finite256.local results/finite.csv
    python3 -B code/orders.py 192 > orders192.local
    python3 -B code/orders.py 256 > orders256.local
    cmp orders192.local orders256.local
    cmp orders192.local results/thresholds.csv

Both pairs of precision runs agreed byte for byte. The manifest covers every file in this archive except itself.

## Check deliberately shifted thresholds

This optional check uses the same arithmetic at 192 bits. It tests the decisive inequality that would be needed if each proposed J_d for d ≥ 5 were one order too early or one order too late. All 996 early and 996 late alternatives failed at the expected inequality in the reference run. This checks how the program responds to incorrect inputs.

    python3 -B - <<'PYTHON'
    import contextlib, io, runpy
    with contextlib.redirect_stdout(io.StringIO()):
        ns = runpy.run_path("code/orders.py")
    rejected = [0, 0]
    for d, j in enumerate(ns["trial"][4:], 5):
        for side, (n, above) in enumerate(((j - 1, True), (j, False))):
            try:
                ns["check"](n, d, above)
            except AssertionError as err:
                assert err.args and err.args[0][:2] == (n, d)
                rejected[side] += 1
            else:
                raise RuntimeError((n, d, above))
    assert rejected == [996, 996]
    print(rejected)
    PYTHON

## Cross-check by direct integration

This optional check evaluates the first branch by variation of constants. For K(t) = exp(t − x + p log(x/t)), we have g(x) = K(m)g(m) + ∫ₘˣ K(t) dt. The enclosure for g(m) comes from Section 4. Validated quadrature replaces the polynomial and log gamma values give the ratio in B. This check shares the analytic bounds, the CSV test positions and the arithmetic library with the main calculation. It uses a separate point x = 65 for the bridge at order 51. All 1,993 decisions agreed.

    python3 -B - <<'PYTHON'
    import csv, resource
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
    resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
    if not __debug__:
        raise SystemExit("Enable assertions")
    from flint import arb, acb, ctx
    ctx.prec = 152

    def integrate(j, d, k, test):
        p = arb(2*j-1)/2
        m = p - arb(2)/3 + 8/(405*p) + 1/(80*p**2)
        x = arb(65) if k is None else p + p.sqrt()*(1 + arb(3*k)/2**61)
        assert j >= 51 and 1 <= d < j and x > p+2
        z = x-p

        def kernel(t, analytic):
            return (t-x + p*(x/t).log(analytic=analytic)).exp()

        val = acb.integral(kernel, m, x, rel_tol=1e-24, abs_tol=1e-24)
        assert val.is_finite() and val.imag.contains(0)
        g = val.real + arb(0, 1/(100*p**2)) * (m-x + p*(x/m).log()).exp()
        B = d*x**(d-1) * ((p-d).lgamma()-p.lgamma()).exp()
        V = (z*g/x-1)/B
        if test == 1:
            assert V > 1 + 1/(10000*p**2), (j, d, V)
        else:
            delta = z*(z+d-1)-p
            assert test == 2 and delta > 0 and j-d >= 51
            U = p/(delta*B)
            assert V < U < 1-1/(10000*(p-d)**3)-1/(10000*p**2), (j, d, V, U)

    integrate(51, 4, None, 1)
    with open("results/thresholds.csv", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 1000
    for d, row in enumerate(rows[4:], 5):
        assert d == int(row["gap"])
        j = int(row["first_j"])
        integrate(j-1, d, int(row["k_before"]), 2)
        integrate(j, d, int(row["k_first"]), 1)
    print("Test 1 passed 997 times. Test 2 passed 996 times.")
    PYTHON

## Rebuild the English paper

Use pdfTeX 1.40.26 and the packages in `paper.tex`. The figure is drawn in the source. Repeat the block in a fresh directory for a second build.

    work=$(mktemp -d)
    cp paper.tex "$work/"
    name=GST_v3.61_EN
    (
        cd "$work"
        export SOURCE_DATE_EPOCH=1797465600 FORCE_SOURCE_DATE=1 TZ=UTC
        pdflatex -interaction=nonstopmode -halt-on-error -jobname="$name" paper.tex
        pdflatex -interaction=nonstopmode -halt-on-error -jobname="$name" paper.tex
    )
    python3 -B code/pdf_check.py "$name.pdf" "$work/$name.pdf"
    sha256sum "$work/$name.pdf"

Two clean builds agreed byte for byte. The distributed PDF carries additional C2PA metadata. The first hash in `results/pdf_check.json` identifies the distributed file and the second identifies the clean build. The script compares extracted text and RGB pixels at 100 dpi on all eight pages. Rendering digests can vary with software versions. The log in `results/tex_build.log` abbreviates a local font map path as LOCAL_TEX.
