# Generative Structural Theory v3.104

**Ten Moving Roots for Five Binary Forms of Degree Nine**

Preprint · 21 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25450170

## Scope

The paper concerns a possible exception to the twice-degree bound for five labelled real binary forms in degree nine. All counts refer to the normalized labelled model. Sections 2–4 assume transcendence degree one over the rationals. Section 3 counts distinct split roots over the algebraic closure. A pair of nonreal conjugates counts twice, and a moving double root counts once.

| Quantity | v3.103 | v3.104 |
|---|---:|---:|
| Moving roots, all simple | at least 6 | at least 10 |
| Moving roots, one double | at least 7 | at least 10 |
| Signed orders, no extra hypothesis | 48 in 14 classes | 48 in 14 classes |
| Signed orders at transcendence degree one with a double root | 48 before testing F | at most 30 in 8 classes |
| Finite tangent ratio fiber at zero or one | 129,600 | 108,486 |
| Ratio level one | 97,200 | 92,988 |
| Fiber at infinity | 32,400 | 30,996 |
| Taylor order at original rank 15 | 97,200 | 92,988 |
| Total if finite | 145,800 | 139,482 |
| Realizations with a double split other than F | 324,000 | 309,960 |
| Integer bases with an infinite fiber | 129,600 | 30,996 |

The signed orders and placements are candidates. Neither existence nor finiteness of the full set follows. The order for the Taylor test is a theoretical upper bound. No series to that order is asserted to have been computed. The conic condition in Section 4 assumes a double root of F at transcendence degree one and primitive degree six in (25). The computational checks are part of the preparation of this preprint. They do not constitute independent review of the mathematical proofs.

## Contents

- GST_v3.104_EN.pdf is the 28-page English paper. It is identical to the separate distribution PDF.
- paper.tex and PROOF_ja.md contain the English source and Japanese proof with 57 matching numbered displays. The Japanese text is provided in Markdown only.
- ZENODO.md contains the registration text. REVIEW.md identifies the input to review record 119, summarizes the revisions and gives a 20-item checklist.
- data/source_sha256.txt records the preceding distribution and seven files copied unchanged from it. The optional previous ZIP is GST_v3.103_distribution.zip, SHA-256 b00316aada44bd3e6b1f0458c58067a0e29fb4681e6c57d328757bb3d1cdc33d.
- SHA256SUMS.txt covers every other file in the archive. The outer digest is supplied separately.

## Replay

From a fresh extraction use Python 3.11 or later with assertions enabled. The preparation environment used CPython 3.12.16, SymPy 1.14.0, NumPy 2.3.5, PyMuPDF 1.26.6 and MuPDF 1.26.11. Use -B to keep the extraction free of bytecode caches. The default replay uses the stored integer certificate and does not require SciPy.

```sh
python -B code/manifest.py ../GST_v3.104_distribution.zip
python -B code/replay.py
python -B code/pdf_check.py
```

The previous ZIP is optional. Pass its path to replay.py for byte comparisons of the seven inherited files. Replay checks eleven logs and regenerates the two TSV outputs in a temporary directory. Programs run sequentially. The limit module caps the process address space at 27,500,000,000 bytes where RLIMIT_AS is available. On platforms without this facility keep the same ceiling externally.

## Reading the checks

- f_support.py inserts the double root into all 384 affine gaps. In results/f_assignments.tsv the row number starts at one and gap numbers start at zero. T follows the expanded affine order. The two final indices start at zero in lexicographically sorted lists of twelve signs at each singleton, with -1 < 0 < 1. A successful choice is counted once even if several cofactors fit.
- sign_recheck.py derives the twelve products from block indicators and tests affine signs by monotonicity. It compares every assignment and verifies the eight full orbits.
- motion.py uses ranks to test nine moving roots when no double root moves. Its nine-digit vectors follow ABFHIJLNO. A line witness records two centers and an extra direction. A degree witness records the moving label X and two pairs, the labels on each plane and the resulting degrees. geometry_check.py constructs the vectors by subsets, checks every witness by integer minors, checks six pairs in (28) and evaluates the point-count inequalities at their vertices.
- lifted.py, poles.py, sections.py and section_check.py are inherited. The numerical bounds printed at the end of sections.log are the v3.103 baseline. The v3.104 bounds are in local_plane.log and geometry_check.log. The modular rank tests give 1,287, 1,285 and 1,287 at 101, 103 and 107 respectively.
- local_plane.py tests the diagonal specialization and the length-four calculation. All seventeen leading forms vanish on the plane with a common first-order direction. The chosen minor is -12320 and the fourth coefficient is 7075/704.
- documents.py checks the bilingual displays, PDF numbers, links, embedded fonts, metadata, reference list and orbit data.

## Pole certificate

The verifier pole_certificate.py uses only integer arithmetic and the Python standard library. Each row is a linear expression in the 21 order variables, with the convention that the row is at most zero. A maximum rule is a list of alternatives, at least one of which holds. The 113 listed rules include 53 used for branching. The proof contains 1,563 integer combinations and 1,655 splits.

A leaf begins with 0, a positive multiplier and a count k. The next k pairs give initial row indices and coefficients. The remaining triples give rule indices, alternatives and coefficients. The combination equals the multiplier times the target in (39) moved to the left side. A split begins with 1 and a rule index followed by one earlier record per alternative. All indices start at zero. The last record requires no assumptions.

The optional generator generate_pole.py uses SciPy 1.17.0 and NumPy to search for a certificate. Run it from a separate empty working directory. It writes pole_certificate.json there and checks it by exact arithmetic. The search reproduced the included file in the preparation environment. Other solvers or versions may return a different certificate. No numerical optimization is needed to verify the included proof.

To regenerate the proof from the extraction, use a new directory beside it and invoke the generator from there. Replace the path below with the path of the extracted distribution.

```sh
python -B ../GST_v3.104_distribution/code/generate_pole.py
```

## Typesetting and PDF comparison

Use pdfLaTeX with the packages in paper.tex. The reference runs used TeX Live 2025/dev (Debian) and pdfTeX 1.40.26. Specify a new output directory outside the extracted tree.

```sh
python -B code/rebuild.py ../build104
python -B code/pdf_check.py ../build104
```

The two clean builds use two passes each, shell escape disabled, a fixed epoch and UTC. The PDF byte sequence changed on storage. Each of the 28 pages matched the original in extracted text and RGB rendering at 100 dpi with the stated renderer. The comparison covers those observables. Exact hashes can depend on toolchain versions.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| Distributed and archived | 314196 | f02cf43bbf44991bb512ef36bad37b3f564893aa7b49233defc911efa4a35454 |
| Typeset A and B | 265818 | 81a69ed4fb304d3ae6be77c5ffe381d0400302e2324ba18eba60aa96b94a6acf |

The MD5 of the distributed PDF is ae31bf675fc7bc5757391687271a7afd. The archived logs and results/pdf_check.json identify the source, toolchain, builds and page comparisons. Use the distributed PDF digest to check the standalone file against the archive and the typeset digest to check a fresh build.
