# GST v3.125 · Preprint

Koji Okino · SD Lab LLC · 23 December 2026  
DOI 10.5281/zenodo.25530358

The article is `GST_v3.125_EN.pdf`. Its source is `paper.tex`. The Japanese proof in `PROOF_ja.md` has the same 25 numbered displays and the two unnumbered identities following (5) and (25). See `ZENODO.md` for publication metadata and `REVIEW.md` for the scope of the checks.

## Reproduction

Run one command at a time in a fresh extraction. Use UTF-8 and keep Python assertions enabled. The recorded environment used Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Both tree checkers use only the standard library. On systems with RLIMIT_AS, the scripts apply an address-space ceiling of 27,500,000,000 bytes or a smaller existing limit. Use the same ceiling on other systems.

```sh
python3 -B code/manifest.py ../GST_v3.125_distribution.zip
python3 -B code/replay.py
python3 -B code/rebuild.py ../build125
python3 -B code/pdf_check.py ../build125
```

The manifest lists all 43 other files. The first command also compares all 44 ZIP members with the extraction. The second compares ten outputs with the logs under `results/`. The last two commands use a new directory outside the extraction for two clean, two-pass builds and compare the results with the recorded TeX output.

The document check also enumerates the 120 label permutations, tests the two that preserve the profile and verifies the five absent quadratics in each surviving word. An optional check uses the preceding release.

```sh
python3 -B code/documents.py ../GST_v3.124_distribution.zip
```

That command verifies the v3.124 ZIP SHA-256 `fdec636ea2efd10f8027b6f8a7e0efb5c86e698db7a830a829f43476e62aa2e3` and compares ten inherited files. The standard replay checks the 38-order input digest without requiring the earlier release. The older 83-order table is included for the inherited module new.py. All new input indices refer to the 38 entries of `data/remaining124.json`.

## Proof format and reconstruction

Indices start at zero. Each order is [representative, signed word, doubled letters]. The file `data/trees125.json` is an array with one [input index, tree] pair per line, so the checkers can process one tree at a time. An internal node is [[triangle index, a, b], left, right]. A leaf is [weights], with weights an increasing list of [row index, nonzero integer] pairs. The row list consists of S, E, W and one weak row per branch from root to leaf. Only equality rows E accept negative multipliers. At least one strict row S has positive weight.

1. Make the common rows from v3.124, Sections 1–4. For the pair rows take slot pairs in increasing lexicographic order, retaining first occurrences separately. Process real quadruples and then real linear residual triples. For each append the two strict comparisons to S and five weak arithmetic–geometric mean rows to W. Use the 165 contrasts in lexicographic order and take combinations in cyclic order starting just after the forced gap. Append the two strict power comparisons to S.
2. For each constant residual form the table of doubled evaluations (4). Take visible real slots in index order and then visible absent letters in FHIJLNO order. Append to E the first row minus each remaining row, without deduplicating this extension.
3. Begin the triangle list with the real quadruples and linear residual triples above. Next take each absent letter in FHIJLNO order and each increasing triple of real slots as in v3.124, (9). For mixed triangles take each linear residual contrast, each visible absent letter in the same order and every increasing pair of visible real slots. Form (5). In both nonreal families choose each term in turn as the left side and keep the other two in their original order.
4. The two children correspond to the Y and Z bounds in (6), with weights a and b respectively. In every case multiply by 256. For both nonreal families double the entire comparison including its log constant. Each integer exponent is checked against both neighboring powers.
5. `check125.py` verifies every leaf, transfers 13 exclusions by reflection and compares the resulting list with `data/remaining125.json`. The separate `audit125.py` derives its rows directly from the words and verifies the same multipliers. The only local module it imports is limit.py. The comparison in `compare125.py` covers all 38 inputs, even unused rows and triangles. The eleven corruption tests in `negative.py` act on copies of the first tree.

Linear programming guided the search for tests and supports. Exact integer calculations supplied the accepted multipliers. The archive contains proof data and verifiers. Exploratory search programs are omitted. Verification requires no numerical solver.

## Symbolic checks

The programs use the endpoint quotients in `cubics122.py`. The article supplies the scheme-theoretic and nonvanishing arguments.

- `reflected125.py` checks the symmetric reduction and the zero remainder in (13).
- `axes125.py` constructs the determinant from v3.120 and checks (16) over the rationals and the Gaussian rationals.
- `constant125.py` checks the coefficient identities, the substitution without dividing by U, and the resultants in (22).
- `zero125.py` checks (23)–(25), interpolates the two outer resultants over the integers and verifies the four reduced bases. The bidegrees (12,12) and (24,24) give a Sylvester degree bound of 576. The program checks preservation of the degrees in v at all 577 interpolation points and tests two extra evaluations. It verifies the reflection identity after (25) by expansion. As a separate check, it reverses the outer elimination using the original D, tests the two extra factors and computes a unit ideal in each case. This second calculation is supplementary to the proof.

## PDF comparison

The archive contains the same PDF as the separate distribution. Storage reserialized the TeX output. The two types of file have separate sizes and digests in `results/pdf_check.json`. The recorded checks compare extracted text and RGB pixels at 100 and 200 dpi on every page.

For another TeX installation, run `python3 -B code/pdf_check.py --visual ../build125`. This still requires the recorded renderer versions, matching text and pixels, and two mutually byte-identical new builds. It reports a difference from the recorded TeX binary without treating that difference alone as a failure.

The build host used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). A private format was built with `fmtutil-user --byfmt pdflatex` using this line in `web2c/fmtutil.cnf`.

```text
pdflatex pdftex language.dat -translate-file=cp227.tcx *pdflatex.ini
```

The format loaded hyphen.tex because language.dat was unavailable. In the private `web2c/updmap.cfg` a Map directive enabled each of cm.map, cmextra.map, symbols.map, latxfont.map, fpls.map and pazo.map. The maps were built with `updmap-user`. A complete TeX installation can use its existing format and maps.
