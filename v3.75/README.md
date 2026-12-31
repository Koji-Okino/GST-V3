# Generative Structural Theory v3.75

Three Wronskians Decide Degree-Thirty Completion

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25326114

After the constant test, count the distinct projective roots of the ten pairwise coprime sextics. Reject fewer than 52. Otherwise choose any squarefree sextic. The three residual Wronskians indexed by the labels outside its pair have a homogeneous gcd of degree eight exactly when a completion exists. The five normalized residuals give the missing quadratics after division by their gcd.

The English preprint is supplied as GST_v3.75_EN.pdf and paper.tex. PROOF_ja.md contains the Japanese proof. ZENODO.md lists the deposit fields. REVIEW.md gives a verification checklist.

## Exact checks

Use Linux or WSL with Python 3.10 or later and SymPy 1.14.0. Each Python entry point sets an address-space limit of 27,500,000,000 bytes or keeps a lower existing limit. Run the following commands sequentially from the extracted directory without Python optimization.

    set -e
    sha256sum -c SHA256SUMS.txt
    python3 -B code/check.py > check.local
    cmp check.local results/check.log
    python3 -B code/local_jets.py > jets.local
    cmp jets.local results/local_jets.log
    PYTHONPATH=code python3 -B -c 'from wronskian75 import E, x, decide; print(decide({e: (x+j)**6 for j,e in enumerate(E,1)}))'

The last command returns ('constants', None). The constant solver in code/base71.py is unchanged from the v3.74 distribution.

## Decision and reconstruction

The public functions in code/wronskian75.py expect a dictionary with all ten keys (i,j) for 1 <= i < j <= 5. Use exact rational polynomials in the module variable x in a chart preserving degree six for all ten inputs. Supply polynomial expressions or SymPy Poly objects. The input checks reject floating-point coefficients, strings, missing or extra keys, incorrect degrees and common factors. Supply only trusted in-memory mathematical objects.

The function decide(data) runs the constant test. On success it computes the number N of distinct roots by polynomial gcds. If N is at least 52, it chooses the first squarefree edge in lexicographic order and computes only the three residuals with labels outside that edge. No factorization into individual roots is needed.

| Output | Meaning |
| --- | --- |
| ('constants', None) | The constant test failed. |
| ('roots', N) | Fewer than 52 distinct roots. |
| ('gcd', g) | The homogeneous gcd has degree below eight. |
| ('completion', 8) | The completion criterion holds. |

A degree above eight for the selected triple contradicts the hypotheses and raises ArithmeticError. The low-level classify function assumes that the stated input and selection conditions have already been checked. The affine gcd alone can miss a common root at infinity. The function common returns its monic affine part, the order at infinity and the total homogeneous degree.

The alternative decide_pair(data, pivot=(1,2)) returns a Boolean by (12), computing two normalized residuals and using the three extra divisions. The separate reconstruct(data) uses all five residuals. It returns None upon rejection, or the dictionaries (a,F). Rehomogenize the five a entries to degree two and the five F entries to degree thirty. The function checks the plane equations, coprimality and all ten differences after recovery. Theorem 6 is a separate characterization and is not required by either decision routine.

## Verification scope

- code/check.py verifies the determinant identity with symbolic coordinates and derivatives. The four-label example (14) tests all matching positions, a repeated root at infinity and nontrivial changes of the normalization factors.
- Rational point values from generic two-row minors test both rank-one and rank-two quadratic forms in Section 6. The synthetic gcd cases cover all orders at infinity from zero through the total gcd degree for every degree from zero through eight, for triples and quintuples. The pair tests use artificial plane data.
- code/local_jets.py uses integer Taylor coefficients at one point. Its variable m denotes the local multiplicity r in (4). Its variable r controls the order of the background variation and ranges over divisors of twice the local multiplicity. For multiplicity m it calculates modulo t^(4m+3) and checks the identities modulo t^(2m+2). This leaves room for loss of precision in taking a square root, differentiating and dividing by a vanishing factor. All ten choices of the colliding pair are covered.
- Formal power series need not extend to global sextics. The four-label example has only six of the ten inputs. The complete sextic test case fails the constant test. No positive end-to-end input, sharpness of the root bound or priority claim is supplied.

## PDF evidence

The two build directories were created empty. Each received the same paper.tex and ran two pdfLaTeX passes with the same job name and fixed date. Both final outputs were compared byte for byte. Each log includes the commands, source SHA-256, exit status and PDF digest for each pass, followed by the final byte count and digest.

| File | What it records |
| --- | --- |
| results/tex_build_A.log | Both passes of build A |
| results/tex_build_B.log | Both passes of build B |
| results/pdf_check.json | Separate digests for the source, distributed PDF, both logs and both TeX outputs, plus shared page fingerprints |
| SHA256SUMS.txt | All files in this distribution except the manifest itself |

The PDF retrieved after storage is the copy in this archive. Its file digest differs from that of the TeX outputs. The extracted UTF-8 text and RGB pixels at 100 dpi agree on all eight pages across all three copies. The distribution contains one English PDF. Use the builds below to regenerate the two TeX outputs.

With PyMuPDF 1.26.6 (MuPDF 1.26.11), check the distributed PDF, source and archived logs against the comparison record.

    python3 -B code/pdf_check.py

For a full reproduction use pdfTeX 1.40.26, LaTeX2e 2024-11-01 patch level 2, the packages listed in paper.tex, and the embedded URW Type 1 fonts. Choose a new directory name for each run.

    python3 -B code/rebuild.py rebuild
    python3 -B code/pdf_check.py rebuild

The second command checks both new PDF files against their logs, compares their bytes, verifies the archived TeX digest and compares each page with the distributed copy. Log paths can vary by installation. TeX packages and font versions can affect the output. Shell escape is disabled and the paper uses no external figure conversion.
