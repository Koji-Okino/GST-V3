# Generative Structural Theory v3.149

**Root Orders, an Excluded Endpoint and Seven Projected Marks for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25626471

## Scope

The English paper has four theorems in five sections. Its source is `paper.tex`. All 43 numbered displays appear in the same order in `PROOF_ja.md`. The deposit metadata are in `ZENODO.md`.

Section 1 treats the real equality problem with no real projective root and negative quadric. The three residual roots occur in opposite orders on the two sides of 7/4. Whether either range can occur remains open. Section 2 treats a different normalized complex scheme with prescribed split degrees. Length two would require distinct endpoints, both different from one, and a nonzero common endpoint expression.

Sections 3 and 4 allow real roots in the equality problem. A double cover with seven projected marks is impossible. The 119 open projections consist of 65 singleton centers and 54 pair centers. Birationality is necessary at 10,821 projections, conditional on realization. All 964 profiles remain candidates. Attainment of degree 18 remains open.

## Projection data

Each line of `data/profiles143.txt` gives five singleton weights followed by ten pair weights in lexicographic order. Keep the leading zeros. Each line of `data/choices149.jsonl` gives one of the 361 choices carried over from v3.148.

| Field | Meaning |
| --- | --- |
| profile | The 15-character profile |
| center | One or two labels numbered from 1 to 5 |
| reflection | True if this choice requires the global reflection |
| result | excluded for the 188 seven-mark choices and open for the other 173 |
| marks | Ordered entries [q, m, w0, w1, pairs] |

Here q is a coordinate triple, m is the multiplicity at q, w0 and w1 are the weights of its two heights, and pairs is a sorted list of sums of heights in matched pairs. The number of projected marks is the length of marks. A center is indexed by (profile, center) and is open if any of its choices remains open. The two enumeration methods check every record with a shared serializer. To inspect the unresolved cases, filter for result equal to open.

| Center | Marks | Open centers | Open choices |
| --- | ---: | ---: | ---: |
| Singleton | 6 | 65 | 115 |
| Pair | 8 | 4 | 4 |
| Pair | 9 | 43 | 47 |
| Pair | 10 | 7 | 7 |
| Total | | 119 | 173 |

The two sets of profiles with open centers are disjoint. There are 65 profiles with open singleton centers and 44 with open pair centers.

## Replaying the calculations

Work in the directory containing this README. The tested versions are CPython 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Keep assertions enabled. The `-B` option prevents cache files in the extracted tree. After installing these dependencies, the following command runs offline using only this archive.

```sh
python -B code/replay.py --full
```

The default runs the first six checks below. Select `--supplement` for the last five or `--full` for all eleven. Use a normal Python environment where the directory of the running script is on the import path. If a safe-path or isolated configuration omits it, include the trusted extracted `code` directory in the module search path for this run. For example, in a POSIX shell with `PYTHONSAFEPATH` set, prefix the command with `PYTHONPATH="$PWD/code"`. Each check must reproduce its complete text log in `results/`, allowing for platform line endings. Use `--serial` for one child process at a time. On systems with RLIMIT_AS, `limit.py` limits each process to 27,500,000,000 bytes of address space or any smaller existing limit.

| Check | What it recomputes |
| --- | --- |
| scale149 | Endpoint one, both branches, exact interpolation, coefficient digests and all final field gcds |
| singleton149 | The 143 canonical lists, linear equations with coincident places, elimination, residue tests, both families via families149, and the projection data |
| pair149 | The signed conic, ten places, norms of extending minors and all 12 exclusions |
| even149 | The root identities, positive expansion, plane section and common ratio |
| documents | Fixed metadata, references, abstracts, numbered displays, profile digest and exact replay line |
| pdf_check | TeX source, archived logs, PDF metadata, links, text, display numbers, replay line and pixels |
| alternate_scale149 | Direct computation of the four resultants in (19) by scaled pseudo-remainders over the integers in v |
| fields149 | The finite cases in characteristic zero, with 17 fields and 114 conjugates counted by list |
| alternate149 | A separate matching of labelled copies, all 361 records, the final counts and the five reflection centers |
| pair_interp149 | The 12 pair cases in (28) via homogeneous interpolation over the biquadratic extension |
| tensor149 | The singleton reconstruction via reconstruct149, the rational quotient algebras and both ranks over the number fields and residue fields |

The two computations of (19) share the input polynomial definitions, direction minors and coefficient serialization. The interpolation uses 7,134 nodes in total across the four computations, plus one extra test per computation. The direct calculation uses no interpolation. Each digest covers signed integer coefficients including internal zeros, in ascending powers, separated by spaces with one final LF.

For Section 4, the two finite tests share the rows and elimination. The default test uses three rational ideal membership checks and 25 residue tests. The number field calculation instead tests all 28 occurrences over characteristic zero. It discards two empty and nine forbidden cases and checks the gradient rank in 17 fields. The order and type of these tests explain their different subtotals. The second projection count applies Theorems 3 and 4 as inputs.

## Additional checks starting from the choice data

The last two checks start from `data/choices149.jsonl`. They share the recorded inputs and FLINT arithmetic. They reconstruct the linear conditions without importing the primary projection or elimination routines.

- `pair_interp149.py` fixes the ten value rows and seven trace rows. Six of those traces determine the quintic once the linear form is fixed. Homogeneous interpolation gives the nonic from the ten values. The last trace and one derivative at a time give two equations on the linear form. The calculation checks the interpolation denominators by their norms, removes the extra determinant scale by exact division, and tests 43 minor norms over all 12 choices. No reduction modulo a prime is needed.
- `reconstruct149.py` reconstructs 143 lists, computes coordinate derivatives by the product rule and takes the square-free part of the excluded factors using partial derivatives. A second pivot order and direct Sylvester determinants over univariate integer polynomials give 122 constant exclusions and 18 finite lists. For the 140 lists with at least two equal pairs, both implementations check a common digest of 1,105 stripped minor entries and 280 eliminants. The digest uses sorted lists, their Python tuple representations and the ordered coefficient triples of each polynomial with leading sign normalized. Running this module alone stops after elimination.
- `tensor149.py` consumes that reconstruction. In the quotient by the two univariate conditions it takes the span of all monomial multiples of the minors. Multiplication by u+v on the resulting quotient gives the field polynomial. Hermite conditions are rebuilt from complete homogeneous symmetric polynomials. Replacing field entries by their rational multiplication matrices multiplies both ranks by the field degree N, giving 17N and 12N. The residue check enumerates base field elements and evaluates the gradient matrix directly.
- Residues are counted by list. The 34 labelled occurrences give 33 distinct triples (prime, U, V). Both routes hash the sorted lines `key p U V`, with spaces between fields and one LF per line. The key joins the marks by semicolons and the strings within each mark by commas. The 114 conjugates in (38) are likewise counted by list.

For the second family of (42), the factor at t = 1/3 concerns the minors extending the selected eleven rows. The family check verifies ranks 10 for those rows and 12 for the whole matrix at this value.

The checks establish polynomial identities, finite eliminations and counts. The sign arguments, the geometric interpretation of the equations and the completeness of the reductions require mathematical review.

## Archive and input comparison

Keep the ZIP outside the extracted directory. To verify the file list, every digest and every ZIP member, run

```sh
python -B code/manifest.py ../GST_v3.149_distribution.zip
```

Without a ZIP argument this checks the extracted files alone. The manifest `SHA256SUMS.txt` lists every other file. Extra files in the extracted tree make the check fail.

For the optional comparison, put the distribution archives of v3.121, v3.143, v3.145, v3.146, v3.147 and v3.148 in a sibling directory named `priors`, keeping names of the form `GST_v3.148_distribution.zip`. Then run

```sh
python -B code/priors149.py ../priors
```

The expected log is `results/priors149.log`. The script checks six ZIP fingerprints, 266 internal hashes, 291 bilingual displays, metadata, selected formulas and twelve inherited files. The cited results are inputs to the proofs.

## Rebuilding the PDF

Choose a new directory outside the extracted tree. The recorded engine is pdfTeX 1.40.26. The script runs pdfLaTeX twice in each of two clean directories, fixing the time, source and job name. The archived logs give the package and font details.

```sh
python -B code/rebuild.py ../build149
python -B code/pdf_check.py ../build149
```

The strict check compares the builds byte for byte with each other and verifies their digest against the recorded TeX output. It also compares the text and the RGB pixels at 100 and 200 dpi on all 22 pages with the distributed PDF, which has additional metadata. Both digests are recorded in `results/pdf_check.json`. If your TeX environment produces different bytes, the following check still requires the two local builds to agree with each other and verifies all the recorded text and pixel digests.

```sh
python -B code/pdf_check.py --visual ../build149
```
