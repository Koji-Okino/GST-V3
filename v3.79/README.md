# Generative Structural Theory v3.79

**Any Six Pairs and at Most One Scalar Test for Degree-Thirty Completion**

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25326555

## Reading the paper

- `GST_v3.79_EN.pdf` contains the English paper. Page 1 gives the six-pair test and a labelled example. Page 3 gives the rule for choosing extra rows. Pages 5–7 prove the degree bounds, pages 7–9 derive and apply the five residue identities, and page 13 gives the matrix sizes.
- `paper.tex` is the English source. `PROOF_ja.md` contains the Japanese proof with the same 29 equation numbers.
- `ZENODO.md` gives the deposit fields. `REVIEW.md` maps the two clarifications to review record 93 and lists ten checks for the preprint.
- `SHA256SUMS.txt` covers every other file in this archive. All paths are relative to the root of the extracted archive.

## Which test to use

The hypotheses include the constant test of v3.74, ten nonzero pairwise coprime rational binary sextics and the normalized constants. All ten factors are used in the polynomial equations. Only the set of congruences varies.

For a direct test choose the six pairs between the parts of a 2+3 partition, or the six pairs outside one label as in v3.78. These fifteen choices skip all Wronskians in the implementation. The theorem for the other 195 choices permits one extra scalar equation. Whether it is ever necessary remains open. For five tested pairs, the rule based on m prescribes at most seven extra equations before elimination. The paper makes no minimality claim. No positive global example is supplied.

With Linux or WSL, set `PYTHONPATH=code` from the extracted root, or add the code directory to the Python module path. The following fragment assumes that the two dictionaries have already been supplied.

```python
from solver79 import x, test79, matrix79, row_plan, recover, forms30

T = [(1,4), (1,5), (2,4), (2,5), (3,4), (3,5)]
rank, s = test79(b, constants, T)
if rank == 24:
    a = recover(b, constants, s)
    F = forms30(b, constants, a)
```

- Use the ten increasing integer pairs as keys of each dictionary. The entries of `b` are exact rational polynomials in the imported variable `x = X/Y` in a rational chart where every sextic has degree six. Use trusted in-memory objects. Floating-point coefficients are rejected.
- Supply the nonzero rational upper-triangular `constants` after the constant test, with the normalization of page 1. The code validates degrees, coprimality, nonvanishing and the five Plücker relations. It does not search for constants or enforce a choice of their normalization.
- `test79` returns `(25, None)` on rejection and `(24, s)` on acceptance. Invalid inputs raise an exception. Homogenize the entries of `s`, `a` and `F` to degrees 4, 2 and 30 respectively. Recovery checks all ten differences and uses the translation with first entry zero.
- `matrix79(b, constants, T)` returns the decision matrix. Its columns run in label order with ascending powers within each quartic. The option `raw=True` omits the extra rows. A rank of 24 for this shorter matrix is sufficient only under a proved criterion.
- `row_plan(T, m)` returns the row kind and count in Section 2, with the direct graphs handled first. In the code, `Lambda` means the A row of (8), `Z` means the C row, and `none` means no extra row. Numerical values of m in the formal tests need not all arise. The code uses the matrix criterion even for m greater than eight, where a direct rejection would also be valid.
- `weighted77.py` supplies exact polynomial operations, validation, Wronskians and the base matrix. `fixed78.py` supplies the recovery routines. The new theorems concern sextics only.

## Reproduce the checks

Use Python 3.10 or newer on Linux or WSL without optimization. The reference run used Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. The programs set the soft address-space limit to at most 27,500,000,000 bytes per process. Run them sequentially. The commands below require Bash, `sha256sum`, `cmp` and pdfLaTeX. Use a fresh directory for the builds.

```bash
set -eu
sha256sum -c SHA256SUMS.txt
work=$(mktemp -d)
for name in count79 branch79 trace79 check_solver79 doc79
do
    python3 -B "code/$name.py" > "$work/$name.log"
    cmp "results/$name.log" "$work/$name.log"
done
python3 -B code/rebuild.py "$work/rebuilt"
python3 -B code/pdf_check.py "$work/rebuilt"
```

The reference TeX installation used pdfTeX 1.40.26, LaTeX2e 2024-11-01 patch level 2, TikZ, MathPazo and the font packages specified in `paper.tex`. The build script sets a fixed date and runs two passes in each of two clean directories. Reproducing a byte digest may require the same TeX distribution, packages and font maps. Page digests depend on the renderer. With no argument, `pdf_check.py` verifies the archived record without rebuilding.

## What the records show

- `count79` enumerates the graph types, the integer allocations in Section 4 and the signed incidence conditions. Surviving integer lists are necessary conditions only.
- `branch79` checks the signs in the normalized quadratic, retained orders after partial deletions, common classes for two pairs and polynomial multiplier dimensions by exact matrices.
- `trace79` checks the symbolic finite-node residues and 690 residues in 138 local models. Four nodes determine the local cubic. The fifth enters the symmetric sums. The models do not assert simultaneous global interpolation.
- `check_solver79` tests row selection, coefficient extraction, invalid inputs and synthetic kernels. Its synthetic matrices and row checks do not establish the existence of sextics passing the full test.
- `doc79` compares the 29 numbered displays after normalizing spacing, notation and prose inside math text commands. It also checks the deposit fields, references, PDF metadata, links, fonts and headers. This is a consistency check of selected features.
- `results/tex_build_A.log`, `results/tex_build_B.log` and `results/pdf_check.json` record the builds, source digest and page comparisons. Shell escape is disabled. The diagram uses TikZ, so the epstopdf warning has no effect. The path to the font map in each log is specific to the build environment.

## PDF comparison

The two clean builds produced identical bytes. The PDF retrieved from storage and included in this archive has a different file digest. Its extracted text and RGB renderings at 100 dpi match both builds on all thirteen pages. Use the first digest for comparison with the standalone file.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| Distributed copy | 230158 | `3eef07a708383daa857ce48a8715f7c0874f6340930f40c573fe434685ef00b4` |
| TeX output A and B | 189746 | `398c42afe659a5bbaae65e7258de030d032c2f00f7974e8bff411982652f9f89` |

## Verification after extraction

The initial archive contained 24 files plus their manifest. After extracting those files, we checked every digest, compared the PDF with the retrieved standalone copy, replayed the five checks and rebuilt the paper in two clean directories. The final archive adds `results/roundtrip.log` and updates the manifest. To reproduce the initial manifest digest from the final one, run the following in the extracted directory.

```bash
grep -v '  results/roundtrip.log$' SHA256SUMS.txt | sha256sum
```

The final ZIP digest is supplied separately. Adding that digest inside the archive would change its value.
