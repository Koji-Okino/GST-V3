# Generative Structural Theory v3.146

**A Quartic Pencil, Scale Directions and Double Covers for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25626420

## Scope and contents

The English PDF and its source `paper.tex` give the arguments in five sections. The 55 numbered displays also appear in `PROOF_ja.md`. The deposit information is in `ZENODO.md`. The 964 input words in `data/profiles143.txt` list the weights of the five singletons followed by the ten pairs in lexicographic order.

Sections 1 and 2 treat degree 18 with no real projective root. The two-column test takes nine labelled, pairwise coprime, monic positive definite quadratics as input. Section 3 addresses a separate complex scheme and assumes that the common endpoint expression in (25) vanishes. Its bounds count distinct directions. Section 4 allows real roots and counts pairs of profiles and supported centers, conditional on realization. All 964 profiles remain candidates. Attainment of degree 18 and existence of length-two fibers remain open.

## Replay

Use the directory containing this README. The tested versions are CPython 3.12.16, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Keep Python assertions enabled. Use `-B` to avoid adding cache files to the extracted tree. No network access or earlier archive is needed for this command.

```sh
python -B code/replay.py --full
```

The default runs the first six checks below. Use `--supplement` for the last two and `--full` for all eight. Each check must reproduce its entire stored text log apart from platform line endings. Use `--serial` to run one child at a time. On systems with RLIMIT_AS, `limit.py` caps the address space of each process at 27,500,000,000 bytes or a smaller existing limit.

| Check | Scope |
| --- | --- |
| pencil146 | Quartic gradients, discriminant, factorizations, second-order expansion, signs in the elimination identities and the coefficient determinant |
| rank146 | Coplanarity, basis change, full and reduced ranks and all 120 minors in each of two examples |
| directions146 | Scale coefficients, reflection, exceptional factors, endpoint resultants and row spans for the bound of five |
| trace146 | Minimum retained pairs, six agreements, reflection, plane bounds and counts by center and profile |
| documents | Metadata, references, section and theorem counts, bilingual equations, input hash and replay line |
| pdf_check | Source, archived build logs, metadata, links, page text, equation numbers, replay command and pixels |
| endpoint146 | Integer interpolation at 275 nodes, two extra evaluations, factorization, divisibility and specialized Sylvester ranks |
| alternate146 | A second enumeration allowing all feasible pair counts with the same earlier multiplicity tests |

The scale checks use `scale146.py` and the determinant and row-space routines in `unit145.py`. Both projection checks start from the same profile list and the tests of v3.145. They enumerate height pairs separately. The scripts check the stated computations. The geometric proofs and the local counting argument following (45) require mathematical review.

## Archive and earlier versions

Keep the ZIP outside the extracted tree. The following checks every digest and compares every member.

```sh
python -B code/manifest.py ../GST_v3.146_distribution.zip
```

Without a ZIP argument the script checks the extracted directory alone. `SHA256SUMS.txt` lists every other file and extra files make the check fail.

For the optional comparison place the distribution archives of v3.121, v3.142, v3.144 and v3.145 in a sibling directory named `priors`, keeping names of the form `GST_v3.145_distribution.zip`.

```sh
python -B code/priors146.py ../priors
```

The expected output is `results/priors146.log`. This checks the four ZIP fingerprints, 179 internal hashes, metadata, 215 bilingual displays, selected formulas and seven inherited files. The earlier proofs are taken as inputs.

## Typesetting

Use a new directory outside the archive. The recorded engine is pdfTeX 1.40.26. The script runs pdfLaTeX twice in each of two clean directories with a fixed time, job name and source. The archived logs give package and font details.

```sh
python -B code/rebuild.py ../build146
python -B code/pdf_check.py ../build146
```

The strict check compares the two clean builds byte for byte with one another and checks their digest against the archived TeX output digest. It also compares extracted text and RGB pixels at 100 and 200 dpi on all 25 pages with the distributed PDF. The latter has additional file metadata. Both digests are in `results/pdf_check.json`. When another TeX environment produces different bytes, the following option still requires the two new builds to agree with each other and checks every page against the recorded text and pixels.

```sh
python -B code/pdf_check.py --visual ../build146
```
