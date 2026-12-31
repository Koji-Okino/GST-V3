# Generative Structural Theory v3.78

Six Linear Congruences Suffice for Degree-Thirty Completion

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25326522

## Result and scope

Fix one label c. In addition to the quartic syzygy Ps = 0, impose one congruence for each pair avoiding c. After the constant test the resulting matrix has rank 24 precisely when the ten sextics admit a degree-thirty completion. Rank 25 excludes completion. This works for each of the five centers, including when factors have repeated roots. Counting distinct roots, evaluating Wronskians and imposing a further scalar equation are all unnecessary for this decision.

The five choices cover five of the 210 six-pair subsets. Theorem 6 treats the corresponding sets for general weights when 3α_c ≥ A − 4. If a choice misses that bound, the theorem gives no decision for that choice. It remains open whether any ten sextics admit such a completion.

The English manuscript is GST_v3.78_EN.pdf. Its source is paper.tex. PROOF_ja.md is the Japanese proof, ZENODO.md contains the deposit fields and REVIEW.md describes the changes in Sections 2 and 7, records the checks after extraction and retains ten questions for comparison with review record 92. SHA256SUMS.txt covers all other files.

## Reproduction

Use Linux or WSL and Python 3.10 or newer. The reference run used Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. The entry points set the address-space limit to 27,500,000,000 bytes or retain a lower existing limit. Run sequentially from the extracted directory without Python optimization.

    set -e
    sha256sum -c SHA256SUMS.txt
    for name in local78 count78 cubic78 residue78 check_fixed78 doc78; do
        python3 -B "code/$name.py" > "$name.local"
        cmp "$name.local" "results/$name.log"
    done
    python3 -B code/pdf_check.py

## Using the decision routines

Put code on the Python import path. Use trusted, exact polynomial data in the variable x from fixed78, in a rational chart with x = X/Y where no input degree drops. The homogeneous proof includes roots at infinity. A chart avoiding the finitely many input roots at infinity makes the degree and gcd checks on input polynomials exact.

Use dictionaries b and constants with all ten increasing pairs (i,j) as keys, numbered from 1 through 5. Use rational polynomial expressions or SymPy Poly objects over ZZ or QQ in x. Supply nonzero rational constants, extended antisymmetrically by the program. For sextics supply the constants from the constant test in reference [1], with c_1j = 1 for j > 1 and c_23 = 1. That preliminary determination is external to this implementation. The validator checks degrees, coefficients, nonvanishing, pairwise coprimality and all five Plücker identities. It permits equivalent rescalings of the constants.

    from fixed78 import fixed_test, recover, forms30, weighted_test, x

    # b and constants have already been supplied.
    rank, s = fixed_test(b, constants, center=1)
    if rank == 24:
        a = recover(b, constants, s)
        F = forms30(b, constants, a)

- fixed_test returns (25, None) or (24, s). All ten factors enter Ps = 0. At center 1 the tested pairs are 23, 24, 25, 34, 35 and 45. Each component of s is homogenized to degree four.
- recover divides one polar row, including its diagonal, by its homogeneous gcd. It accounts for the order at infinity and checks the plane equations. Homogenize the returned a to degree two. forms30 checks all ten pair differences. Homogenize the output to degree thirty with the first entry zero.
- weighted_test(alpha, b, constants, center=None) accepts five nonnegative integer weights as a sequence or a dictionary keyed by label. Their total A must be positive. The default center is the first label of greatest weight. It returns (center, rank, s) for the prescribed plane problem. The matrix has 8A + 5 + 3(A + α_c) rows and 2A + 5 columns. A zero kernel gives s = None. Otherwise s is a generator with homogeneous degrees 2α_i. To recover the underlying plane solution in general degrees one may also use wronskian_test in weighted77.py.
- Invalid input or a center outside the applicable bound raises ValueError. An unexpected kernel dimension raises ArithmeticError. The routines beginning with an underscore assume their inputs have already passed the relevant checks.
- weighted77.py is unchanged from v3.77. Its internal equation numbers and selection rule refer to that version. Use fixed78.py for the two new theorems. The three-column reduction mentioned in Section 8 is optional. The implementation keeps all coefficient rows and columns.

## Evidence in the six logs

1. local78.py checks the polar and determinant identities symbolically. It models ordinary and reversed assignments, partial deletions and the signs at simple omitted roots. The prescribed outside orders come from (8).
2. count78.py enumerates the 25 possible triples of deletion, pair and triple degrees on each of the four labelled edges before imposing the total deletion bound. It tests (12)–(13), the individual capacities and the untouched-edge obstruction. It also checks crossing signs, sorted weight lists up to A = 30 and the degree inequalities in (26)–(27) in a finite range.
3. cubic78.py uses Taylor data through order two at regular points. It checks the signed Wronskian formulas, minors, interpolation at all five nodes and logarithmic derivative identities for constant and varying common divisors.
4. residue78.py checks the residues of J in 48 local models and 77 additional weighted models, including poles and repeated roots. It fits the derivatives at four nodes and uses the fifth value in the symmetric sum. It does not assume that these local models come from global solutions. The first 48 models also test an auxiliary expression called R in the code. That expression is separate from the quadratic R in Section 2 and is unnecessary for the proof.
5. check_fixed78.py checks input rejection, synthetic matrices, extraction of a one-dimensional kernel and reconstruction with three possible orders at infinity. The synthetic matrices and planes exercise individual steps outside the full global hypotheses. The 90 pair differences come from these planes.
6. doc78.py compares numbered displays after normalizing notation, whitespace and prose within text commands. It checks the ordered deposit fields, references, PDF metadata, link targets, page headers and embedded fonts.

The paper gives the arguments independently of the finite checks. The tests provide no global positive example and do not establish novelty.

## PDF evidence

The two archived build logs in results/ record two pdfLaTeX passes in each of two initially empty directories. Each records the source digest, commands, settings, exit status, sizes and output digests. Shell escape is disabled. The diagram is drawn in TikZ. The epstopdf notice about disabled shell escape has no effect on that diagram.

The two TeX outputs agree byte for byte. The standalone PDF retrieved after storage is the copy included here. Its bytes differ from the TeX originals. Extracted text and RGB pixels rendered at 100 dpi match on all twelve pages. Separate file digests and the shared page fingerprints appear in results/pdf_check.json.

Use pdfTeX 1.40.26, LaTeX2e 2024-11-01 patch level 2 and the packages and fonts in paper.tex. The reference builds embed the URW base fonts, including Nimbus Sans. Supply a fresh output directory.

    python3 -B code/rebuild.py rebuild
    python3 -B code/pdf_check.py rebuild

The last command checks both new builds against their logs and the recorded TeX digest, then compares the pages with the distributed PDF. The logs may contain different installation paths. Package, font or renderer versions can affect reproducibility.

## Checking downloaded copies

With both downloads in the same directory, run the following commands there. Use a new directory for the extraction. The examples above and below assume Linux or WSL.

    set -e
    sha256sum GST_v3.78_distribution.zip GST_v3.78_EN.pdf
    mkdir check378
    unzip -q GST_v3.78_distribution.zip -d check378
    cmp GST_v3.78_EN.pdf check378/GST_v3.78_EN.pdf
    cd check378
    sha256sum -c SHA256SUMS.txt
    grep -v '  REVIEW.md$' SHA256SUMS.txt | sha256sum
    python3 -B code/rebuild.py fresh
    python3 -B code/pdf_check.py fresh

Compare the first two file hashes with the delivery record. The hash of the filtered list identifies the 24 files used for the extraction test described in REVIEW.md. The manifest uses UTF-8, LF line endings and bytewise path order. The filtered list excludes the review note, which contains that hash, and the manifest never lists itself.
