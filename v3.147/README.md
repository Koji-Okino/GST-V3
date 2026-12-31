# Generative Structural Theory v3.147

**Scale Fibers, Quadratic Reconstruction and Real Projections for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25626435

## Scope and contents

The English PDF and its source `paper.tex` give the arguments in four sections. The 40 numbered displays also appear in `PROOF_ja.md`. The deposit information is in `ZENODO.md`. The 964 input words in `data/profiles143.txt` list the weights of the five singletons followed by the ten pairs in lexicographic order.

Section 1 considers the complex scheme with prescribed split degrees. Length two is excluded only on the locus where the common endpoint expression vanishes. This includes a double scale. A length-two fiber elsewhere remains an open possibility.

Sections 2 and 3 treat a separate equality problem for real nonics. In Section 2 the polynomial D has no real projective root. In the specified chart, the three labelled products determine the monic factors X_i, conditional on realization. The two examples in the Gram check illustrate the reconstruction algebra only. Section 3 allows real roots and counts supported centers separately for each profile. The new tests exclude 112 double covers and leave 434 open projections. All 964 profiles remain candidates. Attainment of degree 18 is open.

## Replay

Use the directory containing this README. The tested versions are CPython 3.12.16, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Keep Python assertions enabled. Use `-B` to avoid adding cache files to the extracted tree. No network access or earlier archive is needed for this command.

```sh
python -B code/replay.py --full
```

The default runs the first six checks below. Use `--supplement` for the last two and `--full` for all eight. Each check must reproduce its entire stored text log apart from platform line endings. Use `--serial` to run one child at a time. On systems with RLIMIT_AS, `limit.py` caps the address space of each process at 27,500,000,000 bytes or a smaller existing limit.

| Check | Scope |
| --- | --- |
| scale147 | Unit cancellation in the scale algebra, elimination in the direction variable, six symmetric resultants by interpolation, and nine product tests |
| gram147 | Quartic identity, signs, Gram minors, two bases of relations, leading terms, the threshold and reconstruction examples |
| projection147 | Real conjugate branches, reflection determinant, and counts by choice, supported center and profile |
| minors147 | Direct polynomial remainders, a linear norm and fraction-free Bareiss determinants for (4) and (8) |
| documents | Metadata, references, section and theorem counts, bilingual equations, input hash and replay line |
| pdf_check | Source, archived build logs, metadata, links, page text, equation numbers, replay command and pixels |
| negative147 | The six primitive resultants from scale147 checked up to a constant at a total of 4,356 negative integer nodes |
| packets147 | A second count from partitions of individually labelled copies, including the five remaining centers that require reflection |

The first scale calculation uses the coefficient routines from v3.145 and v3.146. The separate calculation in minors147 starts with the split quadratics and compares the signed coefficient lists of all four polynomials by digest. The negative grid check shares the symmetric inputs with scale147 and evaluates the Sylvester resultants in reverse order with sign correction. Its grids are disjoint from the interpolation grids. For each resultant both grids have one more point than the degree bound. The interpolation also uses one extra check point.

The two projection calculations share the 964 profiles and the v3.145 multiplicity tests. They use different algorithms for assembling pairs and for the trace tests. The logs distinguish the 1,622 choices of multiplicities and pair counts from the 546 projections before the new tests. The scripts verify algebraic computations and counts. The arguments about the scale algebra, real roots, normalization and ramification require mathematical review.

## Archive and earlier versions

Keep the ZIP outside the extracted tree. The following checks every digest and compares every member.

```sh
python -B code/manifest.py ../GST_v3.147_distribution.zip
```

Without a ZIP argument the script checks the extracted directory alone. `SHA256SUMS.txt` lists every other file and extra files make the check fail.

For the optional comparison place the distribution archives of v3.121, v3.143, v3.145 and v3.146 in a sibling directory named `priors`, keeping names of the form `GST_v3.146_distribution.zip`.

```sh
python -B code/priors147.py ../priors
```

The expected output is `results/priors147.log`. This checks the four ZIP fingerprints, 188 internal hashes, metadata, 212 bilingual displays, selected formulas and ten inherited files. The earlier proofs are taken as inputs.

## Typesetting

Use a new directory outside the archive. The recorded engine is pdfTeX 1.40.26. The script runs pdfLaTeX twice in each of two clean directories with a fixed time, job name and source. The archived logs give package and font details.

```sh
python -B code/rebuild.py ../build147
python -B code/pdf_check.py ../build147
```

The strict check compares the two clean builds byte for byte with one another and checks their digest against the archived TeX output digest. It also compares extracted text and RGB pixels at 100 and 200 dpi on all 21 pages with the distributed PDF. The latter has additional file metadata. Both digests are in `results/pdf_check.json`. When another TeX environment produces different bytes, the following option still requires the two new builds to agree with each other and checks every page against the recorded text and pixels.

```sh
python -B code/pdf_check.py --visual ../build147
```
