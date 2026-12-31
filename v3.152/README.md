# Generative Structural Theory v3.152

**A Real Root at Equality, Reciprocal Endpoints and Projection Inverses for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25626511

The English paper `GST_v3.152_EN.pdf` has 17 pages, five sections, four theorems and one corollary. Its source is `paper.tex`. The Japanese proof `PROOF_ja.md` has the same 33 numbered displays. See `ZENODO.md` for the deposit metadata and the six direct references.

## Results and scope

1. The gcd of the ten triple Vandermonde products must have a real projective root if its degree is 18. Without real projective roots its degree is at most 16. The proof rules out every normalized triple in the no-real-root test of v3.150. Two real roots counted with multiplicity may be a single double root.
2. In the separate complex problem with prescribed split degrees, reciprocal endpoints force scale fiber length at most one. This includes nonreduced fibers. Length two would require distinct values of u + 1/u and v + 1/v.
3. With labels fixed on the 964 representatives, 54,548 of 62,232 allocations of nonreal pairs pass both the sign tests and the real root requirement. The all-even weight vector retains 511 of its 512 allocations. Attainment of degree 18 remains open.
4. At 32 centers in 32 profiles the mark multiplicities exhaust the arithmetic genus. If realized, 28 admit an inverse given by a conic pencil and four by a cubic pencil. The general existence of a scale fiber of length two also remains open.

## Verification

Extract into a clean directory. Use the Python executable for the environment below, with assertions enabled. No network connection or prior archive is needed for the full replay.

```sh
python -B code/manifest.py ../GST_v3.152_distribution.zip
python -B code/replay.py --full
```

If `PYTHONSAFEPATH` is set, Python may omit the script directory from its import path. For a trusted extraction, keep the setting and add the code directory just for the current command. In a POSIX shell use

```sh
PYTHONPATH="$PWD/code" python -B code/manifest.py ../GST_v3.152_distribution.zip
PYTHONPATH="$PWD/code" python -B code/replay.py --full
```

In PowerShell, use a temporary search path for this process and restore the previous value afterward.

```powershell
$previousPath = $env:PYTHONPATH
try {
    $env:PYTHONPATH = (Resolve-Path -LiteralPath ./code).Path
    python -B code/manifest.py ../GST_v3.152_distribution.zip
    if ($LASTEXITCODE -ne 0) { throw "Manifest check failed" }
    python -B code/replay.py --full
    if ($LASTEXITCODE -ne 0) { throw "Replay failed" }
}
finally {
    $env:PYTHONPATH = $previousPath
}
```

Use the same search path for the optional checks if needed. Avoid isolated mode (`-I`), which ignores `PYTHONPATH`.

The manifest command checks the extracted files and compares them with the ZIP if the path is supplied. It checks for extra files, including bytecode caches. Run it before creating other files in the directory. Each replay check writes to standard output, compared in full to the corresponding log in `results/`. Two child processes can run concurrently. Use `--serial` for one at a time. The guard in `code/limit.py` caps each process at 27,500,000,000 bytes where RLIMIT_AS is available. It does not enforce an aggregate cap across processes.

Tested with Python 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Renderer changes may alter pixel digests. Unicode text files use UTF-8. A single check can be run directly, for example `python -B code/inverse152.py`.


### Standard checks

| Script | Calculation |
| --- | --- |
| even152.py | Derivative tests, all factors in (7), integer resultants, the degree 1030 gcd and both exceptional fields |
| scale152.py | Reciprocal specialization, five components, four direct gcds, local intersection bounds, two primes and final field tests |
| allocation152.py | All 62,232 assignments with the original plane and quadric tests, then with cubic tests |
| inverse152.py | Mark weights at 10,940 centers, genus bounds, ranks and the 32 inverse pencils |
| documents.py | Metadata, references, section guides, bilingual displays, both exclusions in the corollary, all entries of (30), data totals and worked example |
| pdf_check.py | PDF text, renderings, links and bookmarks, archived logs and exact replay line with twelve negative controls |

### Supplementary check

The full run adds `alternate152.py`. At each of the primes 1,000,000,007 and 998,244,353 it evaluates the two large resultants in (9) at 2,470 and 2,522 inputs, respectively, checking input degrees at every point. Lagrange interpolation and reevaluation recover the two degrees and every predicted gcd factor and exponent in each field. It shares the derivation of (7) with the integer computation and does not use its pseudo-remainder sequence. This internal cross-check supplements the characteristic-zero proof.

### Reading the certificates

- `deriv152.py` uses the model, moments and polynomial operations of `even151.py`. Only the previous driver's execution is guarded on import. Before symmetrization the middle two polynomial slots mean k and l. After that step they mean s and p. The code clears only known nonvanishing factors, computes (4) at both specified index sets and checks the transposition identity. It retains the squared factor B.
- `even152.py` divides out the seven factors in (11) to their specified powers. The remaining factors are identified uniquely by degree. It obtains the common p in each number field before taking gcds in s. In the degree 82 field the first gcd in s is quadratic. The derivative test leaves one linear factor and this divides the forbidden denominator.
- `scale152.py` uses the m and n variable slots for M and N. It verifies reciprocal exchange on the five equations before elimination. The code checks the factor u − 1 in both K and L and the specialized degrees 30, 68 and 57 at s = 0. In particular the absolute value of the leading coefficient of D* is 2,554,416. The degree 19,085 for the first large resultant is reported only in the two residue fields. The second degree 17,174 and the gcd degree 5,299 are proved in characteristic zero. The lower bounds at zero and away from zero are 4,125 and 1,174. The terms called extra in (19) are counted for each root. The two degrees in the last table are taken over the indicated number field before reduction.
- The sign search counts 2,590 distinct cubic tests in 44 profiles, identifying order and sign patterns up to overall sign within each profile. In (30) the list for each row equals the set of splits that can carry the sole pair when k = 1. Every passing allocation for that row meets the list. In the last row even an allocation that includes 45 uses at least one of 15, 25 or 35. The search allows repeated adjacent letters. The first occupied type can be fixed by moving the cut and its sign can be fixed by simultaneous reversal of all signs. A bit mask records the nonreal pairs. Each active test reserves five bits for its allowance and a guard bit within those five. A failure for one test discards that word prefix.
- The inverse calculation sums weights only over supported splits other than the center. The orders imposed on the pencil cost at most eight conditions in the cubic case, since a double point imposes three conditions including the value. Both choices of that point are checked.

### Data formats

All three files are ASCII with one record per line, without a header. Read profiles and split labels as strings to keep leading zeroes. A profile lists five singleton weights followed by the ten pair weights in lexicographic order. The profile representatives are those of v3.143. Allocations are counted within each representative, without a further quotient by its stabilizer.

- `data/profiles143.txt` has the 964 profile words in their original order.
- `data/allocations152.txt` has 62,232 rows of four space-separated fields. They give the profile, the decimal mask, a pass bit for the 45 planes and 70 quadrics, and a pass bit after including the new cubics. Bit zero is the first split of weight at least two. The next bit is the next such split. A set bit means exactly one nonreal pair on that split. The final bit records the sign tests alone. Require this bit to be 1 and discard mask 511 of profile 000002222222220 to obtain the 54,548 survivors. Theorem 1 removes precisely that row from the sign survivors. The SHA-256 in the allocation log is for the complete four-column table with LF endings.
- `data/pencils152.txt` has 32 rows giving the profile, center, degree of the projected curve, decreasing mark weights as a digit string and degree of the pencil. Each cubic row represents one center with two allowed choices of double point.
- `results/` contains seven replay logs, the prior comparison, two typesetting logs and the page digests. All large polynomials are generated from formulas during replay.

### Prior archives and typesetting

For the optional provenance check put the six original distribution ZIPs for v3.140, v3.141, v3.143, v3.148, v3.150 and v3.151 in a sibling directory named `priors`. Keep the original names, for example `GST_v3.151_distribution.zip`.

```sh
python -B code/priors152.py ../priors
```

This checks six ZIP digests, 267 internal digests, 318 bilingual displays, eight unchanged files, the guarded driver and selected input statements. It does not reprove the earlier papers. See `results/priors152.log`.

For two fresh two-pass pdfLaTeX builds, choose a new external directory. The reference version is pdfTeX 1.40.26. Use the same fonts and packages for a strict comparison.

```sh
python -B code/rebuild.py ../build152
python -B code/pdf_check.py ../build152
```

The standalone and enclosed PDFs are identical. The distributed PDF includes additional provenance metadata separate from the typeset pages. Compare the two builds byte for byte with each other and with the recorded TeX output. Compare the distributed PDF with them by text and RGB rendering at 100 and 200 dpi on all pages. The original reference hashes and page digests are in `results/pdf_check.json`. With a different TeX environment, `python -B code/pdf_check.py --visual ../build152` permits a mismatch against the recorded TeX binary only after the two fresh builds agree with each other and all text and render checks pass.
