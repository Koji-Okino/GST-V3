# Generative Structural Theory v3.145

**Units on Scale Fibers of Length Two and Birational Projections for Five Binary Forms of Degree Nine**

Preprint • Koji Okino • SD Lab LLC • 26 December 2026  
DOI 10.5281/zenodo.25603261

## Contents

The English PDF and its source `paper.tex` give the proof in five sections. The 51 numbered displays agree with `PROOF_ja.md`. The deposit information is in `ZENODO.md`. Scripts and their expected outputs are in `code/` and `results/`. The 964 input words in `data/profiles143.txt` are inherited unchanged. Digits index the five singletons and then all ten pairs in lexicographic order.

Sections 1 and 2 assume degree 18 with no real projective root. Section 3 concerns the separate complex scheme with the split degrees prescribed in v3.121. Section 4 assumes degree 18 and allows real projective roots. The counts in Section 4 refer to pairs of a profile and a supported center, conditional on realization. None of the 964 profiles has been removed. Both degree-18 attainment and existence of length-two fibers remain open.

## Replay

Run from the directory containing this README. The tested versions are CPython 3.12.16, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Use ordinary assertions and the `-B` flag to avoid cache files in the extracted tree. No network access or precursor archives are needed for the following checks.

```sh
python -B code/replay.py --full
```

The default runs the eight standard checks. The option `--supplement` runs the two longer checks of the scale-fiber calculation. The option `--full` runs all ten. Each child process must reproduce its complete stored text log, apart from platform line endings. Use `--serial` to run one child at a time. On systems with RLIMIT_AS, `limit.py` bounds the address space of each process by 27,500,000,000 bytes or any smaller existing limit.

| Check | Scope |
| --- | --- |
| septic145 | Change of coordinates, quadratic evaluation, exterior identity, two exact ranks and the alternating rank of the kernel generator |
| sign145 | Six polynomial identities underlying the bounds for the two signs |
| identities145 | Affine equations from expansion in eight variables and nine determinant comparisons using polynomial division |
| projection145 | All 10,940 projections, conic evaluation ranks, lines, cubic pencil and 32 equalities for marked multiplicities |
| quartic145 | The involution bound, 807 assignments and the intermediate 625 centers after quartic interpolation |
| fixed145 | Fixed factors and order tests on 787 nonempty systems, leaving 623 open centers |
| documents | Metadata, references, bilingual numbered equations and input hash |
| pdf_check | Source, archived build logs, PDF metadata, links, page text, equation numbers, replay command and pixels |
| unit145 | Four exceptional and twelve ordinary tests including the four symmetric resultants by exact interpolation |
| spans145 | Second verification of all sixteen target inclusions by rational row reduction on transposes |

The two scale checks share polynomial inputs. The second reverses the reduction order and skips the four symmetric interpolations. Only the full calculation in `unit145.py` certifies those eliminations. In its symmetric calculation, the symbols u and v stand for the sum and product of the endpoints. The factor X of the gcd is discarded because the endpoints are nonzero. The five other product tests retain all admissible possibilities. The factor 2v−1 is retained in the final tests. Exact calculations support the arguments in the paper. The scripts do not formally verify the geometric proofs.

## Archive and prior versions

To verify the extracted files and the complete ZIP, keep the archive outside the extraction directory.

```sh
python -B code/manifest.py ../GST_v3.145_distribution.zip
```

The command without the ZIP argument checks the extracted tree alone. SHA256SUMS.txt lists every other file. Additional files make this check fail.

For the optional predecessor check, put the six distribution archives for v3.121, v3.139, v3.141, v3.142, v3.143 and v3.144 in a sibling directory named `priors`, preserving their names of the form `GST_v3.144_distribution.zip`.

```sh
python -B code/priors145.py ../priors
```

The expected output is `results/priors145.log`. The check covers six ZIP fingerprints, 284 internal hashes, metadata, 318 bilingual displays, selected cited statements and 14 comparisons of inherited files. The prior proofs are taken as inputs.

## Typesetting

Use a new directory outside this archive. The recorded engine is pdfTeX 1.40.26. Each of the two clean builds runs pdfLaTeX twice with a fixed time, job name and source. The package and font details appear in the logs.

```sh
python -B code/rebuild.py ../build145
python -B code/pdf_check.py ../build145
```

The strict check compares the two clean builds byte for byte with one another and with the archived TeX output digest. It compares the distributed PDF by page text and RGB rendering at 100 and 200 dpi. The distributed copy has additional file metadata. Its digest and the digest of the direct TeX output are separately recorded in `results/pdf_check.json`. If a different TeX environment produces different bytes, this alternative still requires the two new builds to agree with each other and checks every page against the archived text and pixels.

```sh
python -B code/pdf_check.py --visual ../build145
```
