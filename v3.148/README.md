# Generative Structural Theory v3.148

**Independent Quadratics, Distinct Endpoints and Double Covers for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25626456

## Scope

The English PDF and its source `paper.tex` contain the proofs in four sections. All 39 numbered displays also appear in `PROOF_ja.md`. The deposit information is in `ZENODO.md`. Each line of `data/profiles143.txt` gives five singleton weights followed by ten pair weights in lexicographic order.

Sections 1 and 3 concern equality in the degree bound for real nonics. Section 1 assumes that the common divisor has no real projective root. The three specified quadratics are linearly independent, and the quartic parameter cannot equal 7/4. The existence of a configuration with the all-even profile remains open.

Section 2 concerns a separate normalized complex scheme with prescribed split degrees. On the diagonal the scale fiber has length at most one. A length-two fiber would require distinct endpoints and a nonzero common endpoint expression. These two conditions are necessary.

Section 3 permits real roots. It rules out double covers from singleton centers with total multiplicity ten. Counting centers separately for each profile leaves 249 open projections, down from 434. All 964 profiles remain candidates. Attainment of degree 18 is open.

## Replaying the calculations

Work in the directory containing this README. The tested versions are CPython 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Keep assertions enabled. The `-B` option prevents cache files in the extracted tree. After installing these dependencies, the following command runs offline using only this archive.

```sh
python -B code/replay.py --full
```

If `PYTHONSAFEPATH` is set, Python may skip the script directory when importing local modules. For a trusted copy of this archive, supply the absolute path of its `code` directory in `PYTHONPATH` for the command. In a POSIX shell, from the extracted directory, run

```sh
PYTHONPATH="$PWD/code" python -B code/replay.py --full
```

The default runs the first six checks below. Select `--supplement` for the last three or `--full` for all nine. Each check must reproduce its complete text log in `results/`, allowing for platform line endings. Use `--serial` for one child process at a time. On systems with RLIMIT_AS, `limit.py` limits each process to 27,500,000,000 bytes of address space or any smaller existing limit.

| Check | What it recomputes |
| --- | --- |
| scale148 | Three quadratic quotients, direction equations, diagonal minors, elimination in the product and sum, and all eight endpoint factors |
| projection148 | Conic assignments, maximal minors, possible residual factors, rank and discriminant tests, and counts by center and profile |
| even148 | Endpoint signs, the rank identity, plane sections, nine marks, the cubic relation, polynomial division and the discriminants |
| alternate148 | A second placement count, the conic map, 54 local row systems and five controls for the minor and gradient tests |
| documents | Metadata, bibliography, section and theorem counts, bilingual displays, input digest and replay line |
| pdf_check | TeX source, archived logs, PDF metadata, links, page text, equation numbers, replay line and pixels |
| alternate_scale148 | The two large sum resultants on negative grids, their degrees and every factor in their common divisor |
| extension148 | Exact rank calculations in number fields for the residual factors after a real-root test |
| alternate_even148 | A separate SymPy calculation of the contact identities, division and discriminants |

In (25) the last column gives the factors removed during elimination. The check computes the gcd of the coefficients of N in S and P and verifies that it is u²(u² − u − 1). N retains this factor. The exceptional endpoint tests start from (24) with the changes specified in the paper.

The two large resultants in Section 2 use the same polynomial definitions in both runs. The first uses positive nodes, with an extra evaluation for each resultant. The second uses 4,654 evaluations on negative grids, reversing the order of the inputs and interpolating from the other end. The two negative grids overlap one another. Both are disjoint from the positive grids.

For Section 3, the two enumerations start from the same profiles. The second uses the labelled copies in `packets147.py`. There are 730 choices to exclude, 2,915 assignments and 2,477 distinct lists. The field calculation uses the matrices and candidate factors from the first calculation. It tests the 272 factor occurrences in a different order and uses direct linear algebra over the quotient fields. The totals count each irreducible factor once for each assignment in which it occurs. The 272 occurrences refer to the row selection in `projection148.py`. Using other independent rows can give a different list of factors to test.

The checks verify polynomial identities, eliminations and finite counts. The arguments about real root order, divisibility on the curve, ramification, the scale algebra and descent of the norm require mathematical review.

## Archive and input comparison

Keep the ZIP outside the extracted directory. To verify the file list, every digest and every ZIP member, run

```sh
python -B code/manifest.py ../GST_v3.148_distribution.zip
```

Without a ZIP argument this checks the extracted files alone. The manifest `SHA256SUMS.txt` lists every other file. Extra files in the extracted tree make the check fail.

For the optional comparison, put the distribution archives of v3.121, v3.143, v3.145, v3.146 and v3.147 in a sibling directory named `priors`, keeping names of the form `GST_v3.147_distribution.zip`. Then run

```sh
python -B code/priors148.py ../priors
```

The expected log is `results/priors148.log`. The script checks five ZIP fingerprints, 226 internal hashes, 252 bilingual displays, metadata, selected formulas and ten inherited files. The cited results are inputs to the proofs.

## Rebuilding the PDF

Choose a new directory outside the extracted tree. The recorded engine is pdfTeX 1.40.26. The script runs pdfLaTeX twice in each of two clean directories, fixing the time, source and job name. The archived logs give the package and font details.

```sh
python -B code/rebuild.py ../build148
python -B code/pdf_check.py ../build148
```

The strict check compares the builds byte for byte with each other and verifies their digest against the recorded TeX output. It also compares the text and the RGB pixels at 100 and 200 dpi on all 22 pages with the distributed PDF, which has additional metadata. Both digests are recorded in `results/pdf_check.json`. If your TeX environment produces different bytes, the following check still requires the two local builds to agree with each other and verifies all the recorded text and pixel digests.

```sh
python -B code/pdf_check.py --visual ../build148
```
