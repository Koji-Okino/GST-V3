# Generative Structural Theory v3.80

**Two Wronskians and One Sextic Remainder for Degree-Thirty Completion**

Koji Okino · SD Lab LLC · 18 December 2026 · Preprint  
DOI 10.5281/zenodo.25326634

## Reading guide

The four steps on page 1 of `GST_v3.80_EN.pdf` give a decision without a matrix. Pages 2–4 give the hypotheses, proof and reconstruction. Pages 5–8 give linear alternatives. Pages 9–12 characterize false positives when six congruences are used without a Wronskian check. Page 13 gives the matrix dimensions, limits and references.

The English source is `paper.tex`. The Japanese proof in `PROOF_ja.md` follows the same 32 numbered displays and two unnumbered determinant calculations. `ZENODO.md` supplies the deposit fields. `REVIEW.md` describes the changes, gives two supplementary checks and lists ten items for review record 94, addendum 01. The manifest `SHA256SUMS.txt` covers all other files by relative path.

## Decision and recovery

Use Linux or WSL with Python 3.10 or later and SymPy. From the extracted root, run `export PYTHONPATH=code` before starting Python. Supply trusted, in-memory dictionaries `b` and `constants` indexed by the ten increasing integer pairs (i, j) from labels 1 through 5. Use exact rational polynomials in the imported variable `x` for the sextics, in a chart x = X/Y where all ten retain degree six. A polynomial of smaller degree cannot encode an input sextic in this chart. Intermediate forms may drop degree, including the residual Wronskians. Equation (32) accounts for their orders at infinity.

Supply the nonzero rational constants after the constant test of v3.74, with the normalization on page 2. Failure of that test excludes completion. The validation routines check the keys, degrees, coprimality, exact coefficients and all five Plücker identities. The caller supplies the normalization. These routines do not solve for the constants. Floating-point data are rejected.

```python
from remainder80 import x, remainder_test80, remainder_recover80

# Supply b and constants in this variable.
possible = remainder_test80(b, constants)
```

For reconstruction, use the following call directly. It includes the decision.

```python
answer = remainder_recover80(b, constants)
if answer is not None:
    a, F = answer
```

The procedure rejects a total excess above eight. Among the minimum blocks it takes the first pivot in lexicographic order, then the first squarefree edge in the complementary triangle. It computes two residual Wronskians. The homogeneous gcd must have degree eight and the overlap degree c must be at most two. When c is zero the procedure accepts immediately. Otherwise it checks the coefficient of degree five in one remainder, and also degree four if c is two. Equation (9) gives the other three quadratics. Recovery checks the plane identities and all ten differences, with the first translated form set to zero. Homogenize the entries of a to degree two and the entries of F to degree thirty.

## Linear alternatives

Every row of this table assumes the preliminary checks stated in the paper. All ten sextics enter the data, even when only two congruences are imposed.

| Function and choice | Matrix size | Accepting rank | Location |
|---|---:|---:|---|
| `pair80.lean_test80`, two prescribed crossings with (12) | 97 × 16 | 15 | Theorem 3 |
| `adaptive80.adaptive_test80`, raw=True | 46 × 25 | 24 | Corollary 5 |
| `adaptive80.adaptive_test80`, raw=False | 34 × 16 | 15 | Corollary 5 |
| `pair80.test80`, triangle with a pendant edge | 109 × 25 | 24 | Theorem 6 |
| `pair80.test80`, any five pairs | 115 × 25 | 24 | Theorem 6 |
| `pair80.test80`, any six pairs | 121 × 25 | 24 | Theorem 6 |

```python
from pair80 import eligible_pairs, test80, lean_test80, recover, forms30
from adaptive80 import adaptive_test80

T = [(1, 2), (1, 3), (2, 3), (2, 4), (3, 5)]
p = eligible_pairs(T)[0]
rank, s = test80(b, constants, T, pair=p)
if s is not None:
    a = recover(b, constants, s)
    F = forms30(b, constants, a)

# In this example both prescribed tests cross the split 14 | 235.
rank2, s2 = lean_test80(b, constants, pair=(1, 4), cross=[(1, 2), (1, 3)])
rank3, s3 = adaptive_test80(b, constants, raw=True)
```

- Each call returns `(None, None)` on a failed preliminary test, `(full_column_rank, None)` on a zero kernel or `(accepting_rank, s)` on success. The returned quartics are in label order, keyed by label. Homogenize them to degree four. Invalid mathematical inputs raise an exception.
- `pair80.matrix80` and `pair80.lean_matrix80` return the corresponding matrix or None. For Theorem 6 the default pivot is the first in `eligible_pairs(T)`. For Theorem 3 pick a pivot meeting each of the two tests in exactly one label. Both tests include the degree-eight gcd check.
- `adaptive80.adaptive_matrix80` returns the matrix or None, the pivot or None, and the selected pairs. It uses the first two internal pairs for raw=True. Both modes use the two preliminary steps of Theorem 1, including the overlap bound. The implementation retains two rows of the polynomial system, each giving 17 scalar rows.
- `weighted77.py` provides rational arithmetic, input validation and coefficient matrices. `fixed78.py` provides the polar recovery and translation routines. Their original version numbers identify the source of the reused routines.

## Diagnosing a raw false positive

Here T consists of six tested edges. A false positive means the raw system (10) has a nonzero solution although completion is impossible. Section 4 lists the 15 selections excluded by v3.79.

- For the 135 sets where `obstruction80.obstruction_pairs(T)` is nonempty, call `obstruction80.obstruction80(b, constants, T)`. Its optional `pair` must belong to this list. The returned certificate is `("zero", A, B, None, None)` or `("nonzero", A, B, gamma, h)` in the notation of (21)–(22). The code checks homogeneous coprimality and divisibility.
- For the remaining 60 sets the four omitted edges form a triangle with a pendant edge. Call `interpolate80.interpolate80(b, constants, T)`. A certificate gives `(z, H, s)` in degrees 14, 8 and 4. This routine detects the nonzero-scalar branch for all 210 choices. It uses five Wronskians. For the 60 selections in Theorem 8, v3.79 excludes the zero-scalar branch of a false positive.
- A return of None means that the specified obstruction was absent. This alone gives no positive completion result. Whether these obstructions occur for any admissible global input remains open.

## Reproduce the checks

Use Python 3.10 or later without optimization. The reference run used Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 and MuPDF 1.26.11. The programs limit the soft address space to at most 27,500,000,000 bytes per process. Run sequentially. From the extracted root, use Bash with sha256sum, cmp and pdfLaTeX.

```bash
set -eu
sha256sum -c SHA256SUMS.txt
work=$(mktemp -d)
for name in remainder80 check_adaptive80 check_pair80 obstruction80 interpolate80 doc80
do
    python3 -B "code/$name.py" > "$work/$name.log"
    cmp "results/$name.log" "$work/$name.log"
done
python3 -B code/rebuild.py "$work/rebuilt"
python3 -B code/pdf_check.py "$work/rebuilt"
```

The build uses pdfTeX 1.40.26, LaTeX2e 2024-11-01 patch level 2, TikZ and the font packages in the source. Two clean builds each use two passes and a fixed date. Exact reproduction may require matching packages, font maps and renderer versions. Shell escape is disabled. The epstopdf warning does not affect the TikZ drawing. Font-map paths in the logs belong to the build environment. Without arguments, `pdf_check.py` verifies the stored comparison record against the archived files.

## Scope of the checks

- `remainder80` tests the degree rule in 918 polynomial cases, signed minors, choices of modulus, infinity orders and reconstruction.
- `check_adaptive80` enumerates 43,098 formal excess vectors, checks all 45 choices of two edges and exercises the two small matrices.
- `check_pair80` counts eligible pivots, verifies signed Wronskians, tests 66 degree and infinity cases, and checks matrix actions, ranks and recovery.
- `obstruction80` checks the two alternatives on synthetic binary forms, including homogeneous division at infinity.
- `interpolate80` checks the interpolation and reconstruction procedure, including degree drops and rejection cases.
- `doc80` compares all 32 numbered displays after normalizing notation, spaces and prose in math text commands. It checks the deposit fields, reference lists, metadata, link targets, page headers and embedded fonts.

The combinatorial counts concern formal inputs. Some synthetic checks substitute prescribed minors, Wronskians, validation results or matrices to isolate a particular algebraic step. For instance, the four rank controls in `check_adaptive80` supply the output of `_adaptive` directly. No check supplies a global degree-thirty completion or a global false positive. No minimality or priority claim is made.

## PDF and archive verification

The two clean TeX outputs are byte-identical. The first digest below identifies the PDF in this archive. The standalone copy retrieved from storage has a different file digest. Its extracted text and RGB rendering at 100 dpi agree with both builds on every page. The retrieved copy is included in the ZIP.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| Distributed copy | 226737 | `88c7e9b79354b745f3be912cbe77c5a5427e3e07e3fd25e673f97a5e3130f82c` |
| TeX builds A and B | 186375 | `2482ef583134c4be75d18efe6672f8498cda05cd2b356d177d6ce855aa536e17` |

The initial archive contains 27 files and their manifest. The extraction check compares them with the source files, verifies the standalone PDF, replays the six stdout logs and rebuilds the paper twice. The distributed archive adds `results/roundtrip.log` and updates the manifest. The initial manifest digest is reproducible from the distributed one.

```bash
grep -v '  results/roundtrip.log$' SHA256SUMS.txt | sha256sum
```

The ZIP digest is provided separately.
