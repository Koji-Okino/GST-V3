# Generative Structural Theory v3.103

**Jet Lifting and Double Roots for Five Binary Forms of Degree Nine**

Preprint · 21 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25450150

## Scope

The five forms are distinct real binary forms of degree nine, including zero, with gcd one. We study the case in which the gcd of their ten triple Vandermonde products has degree greater than 18. All counts refer to normalized labelled real realizations.

| Result | Hypothesis | Location |
|---|---|---|
| A jet lifts one order exactly when the size-34 minors of the octic matrix vanish on it. The size-28 sextic test also works if W is nonzero. | Original Jacobian rank 15 and nonzero first derivative | (10)–(25) |
| At least six distinct split roots move, or at least seven if there is a double root. Only F, the split for {1,2}, can be double. | Transcendence degree one and a nonzero derivation | (26)–(46) |
| The 13-coordinate presentation uses six quadrics and eleven cubics. One pair of tests can be dropped, giving five quadrics and ten cubics. | On the normalized open set | (47)–(57) |
| Each fiber of g or q has at most 129,600 points, or 97,200 at level one. Each fiber at infinity has at most 32,400. | No finiteness assumption | (58)–(78) |
| Testing through Taylor order 97,200 suffices to detect a nonconstant real analytic arc. | Original Jacobian rank 15 | (79) |
| The full set has at most 145,800 points. | Only if the full real set is finite | (80)–(81) |
| At most 129,600 integer bases have an infinite fiber. At most 324,000 points have a double split other than F. | No finiteness assumption | (82)–(83) |

The full 17-equation list is used for the degree argument. The 48 signed words in 14 classes remain candidates. Neither the empty double-root support nor the support {F} is known to occur at transcendence degree one. Existence of a realization, finiteness of the full real set and the twice-degree bound in degree nine remain open.

## Contents

- GST_v3.103_EN.pdf is the 36-page English preprint. The source is paper.tex. Its 83 numbered displays also appear in PROOF_ja.md.
- ZENODO.md contains the registration fields. REVIEW.md describes the revisions and lists 18 proof checks.
- data/ contains the two unchanged tables from the final v3.102 archive and a digest list for them and the three unchanged source modules.
- code/ contains the checks and build utilities. results/ contains their outputs. The auxiliary tests in lifted.py include a smaller six-quadric restriction. The eight-equation argument of the paper uses sections.py and section_check.py.
- SHA256SUMS.txt covers all files except itself. Extract in a new directory and keep all fresh build output outside that directory.

## Reproduction

The recorded environment used Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Use a normal Python interpreter with assertions enabled. Run the following in the extracted directory.

```sh
python -B code/manifest.py
python -B code/replay.py
python -B code/pdf_check.py
```

The first command accepts an optional path to this ZIP. The second accepts an optional path to GST_v3.102_distribution.zip for direct comparison. The previous archive has SHA-256 3af8ab286a6dc6745e37e611460f229e51536cc38019dd1de24301d729c56791. In its absence the five inherited files are checked against the recorded digests. No download is required for these checks once dependencies are installed.

The replay runs thirteen checks sequentially and compares their output to the logs, normalizing CRLF to LF. It regenerates both sign tables byte for byte. A separate enumeration in sign_check.py checks the same 150 records as multisets, preserving input row numbers. The polynomial tests in poles.py include the correction term in the reflection identity (69). Do not use Python optimization options. The limit module caps the process address space at 27,500,000,000 bytes where RLIMIT_AS is available. The package needs no GPU. The checks do not attempt to solve for a GST realization.

## PDF builds

The recorded engine is pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). Install pdfLaTeX with the packages listed in paper.tex and the corresponding fonts. To compare two new two-pass builds, give a directory that does not yet exist.

```sh
python -B code/rebuild.py ../rebuild103
python -B code/pdf_check.py ../rebuild103
```

The recorded build logs identify the engine and the source hash. Exact file digests and pixel comparisons depend on the TeX, font and rendering environment. Rebuilds A and B were identical. The stored PDF has a different byte representation. Its extracted text and RGB pixels at 100 dpi agree with both builds on all 36 pages. The PDF in this archive is the distributed copy.

| File | Bytes | SHA-256 |
|---|---:|---|
| Typeset A and B | 289802 | 1a0423e739f35481417ac680b62f1967ca3503564e15b53c121501f039864f89 |
| Distribution PDF | 342153 | 2a0928d2f39aab5113512b0da87f3e6cd7ab664843a72527a292bd73af684670 |

The distribution PDF has MD5 5ba31829c09ee3173aaa6952251b97f2. The archive digest is provided separately from the archive.
