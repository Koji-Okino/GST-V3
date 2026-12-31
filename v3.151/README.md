# Generative Structural Theory v3.151

**Birational Projections, the All-Even Profile and Opposite Endpoints for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25626492

The English paper `GST_v3.151_EN.pdf` has 24 pages, five sections, four theorems and a corollary. The source is `paper.tex`. All 55 numbered displays appear in the same order in the Japanese proof `PROOF_ja.md`. The deposit metadata and five references are in `ZENODO.md`.

## Results and scope

1. For equality with no real projective root, the region with negative Q and quartic parameter below 7/4 is impossible. The remaining normalized triples form a finite set, at most 30 per fixed h and at most 11,652 in total. These are upper bounds. The computation does not enumerate real solutions.
2. In the separate normalized complex scheme, opposite endpoints force scale length at most one, even for a nonreduced fiber. Together with v3.148, length two requires distinct endpoint squares.
3. The ten projected marks of the last seven choices impose a symmetric sextic condition. A centered coordinate gives an explicit reconstruction of the quartic in a single real parameter and two signs.
4. Every supported projection in a realized equality profile must be birational. The last seven possible double covers fail both height tests. All 964 profiles remain candidates. Existence of a real configuration attaining 18 and the general exclusion of scale length two remain open.

## Verification

Extract into a clean directory. Use the Python executable for the environment below, with assertions enabled. No network connection or prior archive is needed for the full replay.

```sh
python -B code/manifest.py ../GST_v3.151_distribution.zip
python -B code/replay.py --full
```

If `PYTHONSAFEPATH` is set, Python may omit the script directory from its import path. For a trusted extraction, keep the setting and add the code directory just for the current command. In a POSIX shell use

```sh
PYTHONPATH="$PWD/code" python -B code/manifest.py ../GST_v3.151_distribution.zip
PYTHONPATH="$PWD/code" python -B code/replay.py --full
```

In PowerShell, use a temporary search path for this process and restore the previous value afterward.

```powershell
$previousPath = $env:PYTHONPATH
try {
    $env:PYTHONPATH = (Resolve-Path -LiteralPath ./code).Path
    python -B code/manifest.py ../GST_v3.151_distribution.zip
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

Tested with Python 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Renderer changes may alter pixel digests. Unicode text files use UTF-8. A single check can be run directly, for example `python -B code/lift151.py`.


### Standard checks

| Script | Calculation |
| --- | --- |
| even151.py | Reciprocal sextics, real root isolation, interpolation with signs, elimination, component tests, the cyclic obstruction and numerical bounds in (16)–(17) |
| scale151.py | Six irreducible factors, direct resultants, infinity and finite local intersection bounds, modular calculation at 1,000,000,007 and final field tests |
| grid151.py | Trace sums, divided differences, two cubics, symmetric sextic and centered coordinate formulas |
| lift151.py | The quartic parameters and signs, interpolation for five rows, a four-column system for two reflections, norms and root counts |
| count151.py | Heights derived from the split weights, seven input rows and the final counts conditional on the exclusions |
| documents.py | Metadata, statements, guide ranges, display equality, height table and degree lists |
| pdf_check.py | Text and rendering, bookmarks and links, build records and exact replay command with twelve negative controls |

### Supplementary checks

The full run also uses `rank151.py` for the original norm, trace and derivative matrix in 18 columns. It shares the field operations and quartic reconstruction with `lift151.py`. Its final minors use generic pivots, so their values specialize even at pivot zeros. A degree of −1 in the log represents an identically zero polynomial. For the row order of (54), the first extending minor vanishes in both starred rows. The other three suffice in each row. The script then reverses the input rows before choosing pivots. The new gcd degrees are 399, 358, 430, 430, 361, 348 and 338. Both row orders exclude every admissible real root in all seven cases. The second supplementary check `scale_prime151.py` repeats the modular upper bound at 998,244,353. Both scripts are internal cross-checks.

### Reading the certificates

- In (5), remove all powers of excluded factors from each polynomial before taking resultants. For case II at `t=2`, the orders in `k` of the two input polynomials and the excluded product are 2, 6 and 6. Keeping a factor of `k` in just one equation can create a spurious record. The common denominator in (11) is checked against (9) and the brackets joining the two sign groups.
- In (19), reflect the original four equations before projecting. The substitution `(u,m,n) -> (-u,n,m)` negates each polynomial and exchanges the two endpoint pairs. No symmetry of the two projected polynomials is needed.
- The final five lines labelled `Last test` in `scale151.log` give the factor, the two degrees in `n` over the corresponding number field, and the modular gcd degree. The code checks that reduction preserves the specialized degrees.
- In (47)–(54) the signs of both square roots are covered by the norm. Both height tests check the 45 pairwise parameter brackets, all ten nonzero coordinates used for the heights and the factors of the final denominators.

### Input and output data

- `data/profiles143.txt` contains the 964 profiles in the original order. The 15 digits give the five singleton weights followed by the ten pair weights in lexicographic order.
- `data/choices150.jsonl` is the complete 173-row record from v3.150. Its seven open rows are the input to Section 4. `data/choices151.jsonl` gives the same seven rows with result `pair-ten`, meaning excluded by the ten-mark argument. The star in (48) records the required global reflection.
- Each mark records its three coordinates, multiplicity, counts of heights zero and one, and the list of height sums for pairs. The ten marks are smooth, giving at most one pair per mark. The two centers in the same profile are counted separately.
- `results/` holds the nine comparison logs, the optional prior check, the two build logs and the page digests. No full expansion of the large resultants is required as a separate input.

### Prior archives and typesetting

Place the five distribution ZIPs for v3.143, v3.146 and v3.148 through v3.150 in a sibling directory named `priors`. Use the original names, for example `GST_v3.150_distribution.zip`.

```sh
python -B code/priors151.py ../priors
```

This checks five ZIP digests, 230 internal digests, 245 bilingual displays, eight inherited files and selected inputs. It does not reprove the prior results. See `results/priors151.log`.

For two fresh two-pass pdfLaTeX builds, choose a new external directory. The reference version is pdfTeX 1.40.26. Use the same fonts and packages for a strict comparison.

```sh
python -B code/rebuild.py ../build151
python -B code/pdf_check.py ../build151
```

The standalone and enclosed PDFs are identical. The distributed PDF includes additional provenance metadata separate from the typeset pages. Compare the two builds byte for byte with each other and with the recorded TeX output. Compare the distributed PDF with them by text and RGB rendering at 100 and 200 dpi on all pages. The original reference hashes and page digests are in `results/pdf_check.json`. With a different TeX environment, `python -B code/pdf_check.py --visual ../build151` permits a mismatch against the recorded TeX binary only after the two fresh builds agree with each other and all text and render checks pass.
