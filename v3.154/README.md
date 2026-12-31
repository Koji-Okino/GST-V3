# Generative Structural Theory v3.154 — Eighteen Real Roots and Six Sextic Projections for Five Binary Nonics

Preprint • Koji Okino • SD Lab LLC • 27 December 2026  
DOI 10.5281/zenodo.25626556

The English preprint GST_v3.154_EN.pdf has 13 pages, 6 sections, 3 theorems, one corollary and 39 numbered displays. The source is paper.tex. PROOF_ja.md gives the Japanese proof with the same displays. ZENODO.md contains the deposit fields and the three direct references.

## Results

For five distinct real binary forms of degree nine that include zero and have gcd one, we construct an example in which the gcd of the ten triple Vandermonde products has 18 distinct real projective roots. This attains the degree bound with every root real. The coefficients lie in a totally real cubic field. We certify the finite roots by alternating signs at 18 rational points.

We classify the four remaining profiles among the six sextic projections with zero residual genus bound. Two cubic pencils recover the parameter and reduce the height conditions to polynomial equations. The four profiles give nine real classes with labels fixed and eight up to relabelling. Their minimum coefficient field degrees are 1, 3, 7 and 6, respectively.

Together with the two previously classified profiles, the six profiles give eleven labelled classes and ten up to relabelling. All have squarefree gcd. Across the 964 candidate profiles, 54,498 allocations of nonreal conjugate pairs remain in 43,774 orbits.

The uniqueness assertion for 18 real roots is restricted to the six profiles in the corollary. At degree 18, real multiplicities 8, 14, 16 and 18 are attained. Zero is excluded. The cases 2, 4, 6, 10 and 12 remain open. The separate complex scale fiber question is unchanged.
The allocation counts are upper bounds. Imposing the four proved obstructions to rational coefficients leaves at most 960 profiles, 54,490 assignments and 43,766 orbits.

## Verification

Extract into a clean directory. Use the Python executable for the environment below, with assertions enabled. No network connection or prior archive is needed for the full replay.

```sh
python -B code/manifest.py ../GST_v3.154_distribution.zip
python -B code/replay.py --full
```

If `PYTHONSAFEPATH` is set, Python may omit the script directory from its import path. For a trusted extraction, keep the setting and add the code directory just for the current command. In a POSIX shell use

```sh
PYTHONPATH="$PWD/code" python -B code/manifest.py ../GST_v3.154_distribution.zip
PYTHONPATH="$PWD/code" python -B code/replay.py --full
```

In PowerShell, use a temporary search path for this process and restore the previous value afterward.

```powershell
$previousPath = $env:PYTHONPATH
try {
    $env:PYTHONPATH = (Resolve-Path -LiteralPath ./code).Path
    python -B code/manifest.py ../GST_v3.154_distribution.zip
    if ($LASTEXITCODE -ne 0) { throw "Manifest check failed" }
    python -B code/replay.py --full
    if ($LASTEXITCODE -ne 0) { throw "Replay failed" }
}
finally {
    $env:PYTHONPATH = $previousPath
}
```

Use the same search path for the optional checks if needed. Avoid isolated mode (`-I`), which ignores `PYTHONPATH`.

The manifest lists 33 digests. With the manifest itself, the ZIP contains 34 files. The manifest command checks the extracted files and compares them with the ZIP if the path is supplied. It checks for extra files, including bytecode caches. Run it before creating other files in the directory. Each replay check writes to standard output, compared in full to the corresponding log in `results/`. Two child processes can run concurrently. Use `--serial` for one at a time. The guard in `code/limit.py` caps each process at 27,500,000,000 bytes where RLIMIT_AS is available. It does not enforce an aggregate cap across processes.

Tested with Python 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Renderer changes may alter pixel digests. Unicode text files use UTF-8. A single check can be run directly, for example `python -B code/real154.py`.


### Checks in this release

| Script | Calculation |
| --- | --- |
| pencils154.py | Derive the marks from the differences, check the two pencil orders, the inverse identities, leading coefficients and the rational case A. |
| eliminate154.py | Recreate the five polynomial conditions from (24), eliminate over the integers, remove forced collisions in the exact fields and recover the unique parameter vectors. |
| tuples154.py | Construct all four tuples, check the ten products, affine gcd, order at infinity, split congruences, real embeddings and the field involution. |
| orbits154.py | Recount all masks, stabilizers, direct orbits and Burnside sums, including the extra restrictions for rational coefficients. |
| documents.py | Check bilingual display identity, metadata, cited titles and input tables. |
| pdf_check.py | Check the distributed pages, metadata, links, selected extracted formulas, command, twelve malformed commands and both build logs. |
| real154.py | Expand the example in Section 2 separately and verify all 126 strict sign tests over the stated rational interval. |

The first six checks run with --standard. The last runs with --supplement. Use --full for all seven. To focus on the example, run real154.py directly. It uses its own coefficients and polynomial formulas and does not read the parameter table. Both calculations of the example use SymPy.

### Data and conventions

The four text tables are unchanged from v3.153. The new file parameters154.json contains the field elements used in (24), represented by lists in descending powers of the indicated root of (4) or (30). Each string is an exact rational number. An empty list represents zero. The value x in B is a dummy. In A use (21) and the rational pair on page 8. A single field calculation covers all real embeddings of each irreducible polynomial.

- profiles143.txt lists the 964 fixed representatives. Treat all profile words as strings. The first five digits give singleton weights. The next ten give pair weights in lexicographic order.
- allocations152.txt has 62,232 rows. Each gives the profile, decimal mask, acceptance bit for planes and quadrics, and acceptance bit including cubics. Only weights at least two get a bit, in the same order as the profile, starting at the least significant bit. A set bit denotes a nonreal pair. This release imports the sign results of v3.152. To recover the v3.153 set, require the last bit of acceptance, exclude mask 511 of 000002222222220 and retain only mask 16 for 210001211333010 and mask 6 for 211001111003133.
- pencils152.txt gives the profile, center, plane degree, mark weights in decreasing order and degree of the pencil for each of the 32 centers.
- minimum153.txt lists all 29 candidate orbits with real multiplicity two. The four fields are the profile, least mask in the orbit, orbit size and comma-separated split:real-multiplicity entries. A 2 on a split permits either two distinct real roots or one double root. These are candidates for further study.

For v3.154 restrict A, B, C and D to the masks in (38). Two labelled classes of D have the same mask. For rational candidates also drop B, C, D and the v3.153 profile 211001111003133. Earlier sign decisions are input data.

### Optional provenance checks

Place the three original distribution archives of v3.151, v3.152 and v3.153 in a sibling directory named priors, with names of the form GST_v3.153_distribution.zip.

~~~sh
python -B code/priors154.py ../priors
~~~

The check compares three ZIP digests, 123 internal digests, 136 bilingual displays, six unchanged files and selected text from the cited results. Its output is recorded in results/priors154.log. The replay does not require these archives and does not repeat the earlier proofs.

### Typesetting

For two fresh two-pass pdfLaTeX builds, choose a new external directory. The reference version is pdfTeX 1.40.26. Use the same fonts and packages for a strict comparison.

```sh
python -B code/rebuild.py ../build154
python -B code/pdf_check.py ../build154
```

The standalone and enclosed PDFs are identical. The distributed PDF includes additional provenance metadata separate from the typeset pages. Compare the two builds byte for byte with each other and with the recorded TeX output. Compare the distributed PDF with them by text and RGB rendering at 100 and 200 dpi on all pages. The original reference hashes and page digests are in `results/pdf_check.json`. With a different TeX environment, `python -B code/pdf_check.py --visual ../build154` permits a mismatch against the recorded TeX binary only after the two fresh builds agree with each other and all text and render checks pass.
