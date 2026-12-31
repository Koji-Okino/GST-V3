# Generative Structural Theory v3.76

Six Linear Congruences and One Scalar Test for Degree-Thirty Completion

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25326340

After the constant test, either choose any seven pairs or first check that there are at least 52 distinct projective roots and choose the six pairs avoiding one label. In the second method we impose a single scalar equation unless a sextic through that label has a repeated root. Both tests reduce to a rank computation with three columns after the preliminary checks. The pair selection and rank conditions are proved in Theorems 1 and 2 and Proposition 4.

The English preprint is supplied as GST_v3.76_EN.pdf and paper.tex. PROOF_ja.md is the Japanese proof. ZENODO.md gives the deposit fields. REVIEW.md lists ten items for review.

## Reproduce the exact checks

Use Linux or WSL, Python 3.10 or later, SymPy 1.14.0 and PyMuPDF 1.26.6 (MuPDF 1.26.11). Python entry points set an address-space limit of 27,500,000,000 bytes or retain a lower existing limit. Run the commands sequentially without Python optimization from the extracted directory.

    set -e
    sha256sum -c SHA256SUMS.txt
    for name in check ratio76 local76 hankel76; do
        python3 -B "code/$name.py" > "$name.local"
        cmp "$name.local" "results/$name.log"
    done
    python3 -B code/pdf_check.py
    PYTHONPATH=code python3 -B -c 'from linear76 import E,x,decide,seven,reconstruct; b={e:(x+j)**6 for j,e in enumerate(E,1)}; print(decide(b),seven(b),reconstruct(b))'

The example returns ('constants', None) twice, followed by None.

## Decision and reconstruction

Use the public functions in code/linear76.py with a dictionary of the ten pairs (i,j), 1 <= i < j <= 5. Supply trusted SymPy polynomial expressions or rational Poly objects in the module variable x. Choose a rational point at infinity that is a root of none of the sextics. Inputs must be nonzero, pairwise coprime and have affine degree six. The algorithms use exact rational arithmetic. The routines support sextics. The weighted theorem is proved in the paper.

- decide(data, center=None) applies the constant test and the root bound. By default it chooses the first label of the first nonsquarefree pair, or label 1 if all inputs are squarefree. A supplied center in 1 through 5 overrides that choice. The six pairs off that label are used. The extra scalar row is omitted precisely when a pair through the center has a repeated root.
- seven(data, edges=None) applies the constant test followed by the criterion for seven distinct pairs. The default takes the first seven in lexicographic order. No derivative value or preliminary root count is needed.
- reconstruct(data) uses decide, then one polar row and its homogeneous gcd. Rehomogenize the returned dictionaries (a,F) to degrees two and thirty respectively. The code checks the factor conditions and all ten differences. Rejection returns None.

| Decision output | Meaning |
| --- | --- |
| ('constants', None) | No consistent normalized constants |
| ('roots', None) | Fewer than 52 distinct projective roots |
| ('seed', None) | Dependent functionals in (13) |
| ('rank 3', None) | The remaining linear system is injective |
| ('completion', t) | Rank two, with t a dictionary of quartics up to scale |

Rehomogenize t to degree four. Divide each entry by its kappa to get s. The two linear constraints on five coefficients in (13) leave a three-dimensional space. The implementation constructs its basis with a nonzero two-by-two minor. The final matrix has three columns. It keeps all four degree-five lift checks and the two full coefficient rows of Ps, giving 74, 75 or 80 scalar rows. A rank below two at this stage contradicts the hypotheses and raises ArithmeticError.

The input routines, constant solver and definitions of Q and kappa are imported from unmodified copies of base71.py and wronskian75.py in v3.75. The v3.76 decisions require no Wronskian gcd. The scalar test reads the leading coefficients of the sextics. Here the gcd used in reconstruction is taken on a row of the polar form.

## What the checks cover

- check.py covers the algebraic identities, counting and coverage, lifts of synthetic quadratic squares, affine degree loss, matrix assembly, negative branches and reconstruction from synthetic minors. Its matrix assembly examples exercise code paths on data outside the hypotheses. In its 180 product reductions the three residues agree by construction.
- ratio76.py starts from polynomial columns. It computes three ratios separately from the minors modulo z^(2r) in each of 180 local models (10 pairs, 6 multiplicities, 3 column choices). It also checks the exact order 2r for 540 cross products. Changing one minor and its antisymmetric counterpart breaks agreement even modulo z^r in each of 180 controls. These minors model the local Plücker relation. They need not be constant multiples of squares of global sextics.
- local76.py uses polynomial columns over the integers and a mixed coefficient with denominator z^r. It checks the local identities in the two classes, including partial poles, and breaks the syzygy in control cases.
- hankel76.py implements the optional two-modulus calculations. Its recover function can return a candidate even when the unsquared ratios are incompatible. Equation (17) gives a worked example. The two-modulus tests are separate from both decision functions.

The examples do not give ten sextics passing the constant and completion tests. The existence of such an input, attainment of 52 and the sufficiency of six congruences alone for all squarefree inputs remain open. No claim of priority is made.

## Reproduce the PDF

The archived logs record two pdfLaTeX passes in each of two empty directories with fixed job name and date. They include the source digest, commands, exit codes and PDF digests. The two final TeX outputs agree byte for byte. The distributed PDF in this archive is the standalone copy retrieved after storage. Its bytes differ from those of the TeX outputs. The comparison record in results/pdf_check.json tracks both kinds of digest, both logs and matching page fingerprints for text and RGB at 100 dpi.

Use pdfTeX 1.40.26, LaTeX2e 2024-11-01 patch level 2, the packages in paper.tex and the URW Type 1 fonts. Choose a fresh directory for each run.

    python3 -B code/rebuild.py rebuild
    python3 -B code/pdf_check.py rebuild

The second command verifies both regenerated PDF files against their logs and the archived TeX digest, and compares all eight pages with the distribution. Log paths can vary by installation. Different font, TeX or renderer versions may affect the results. Shell escape is disabled. No external figure conversion is used.
