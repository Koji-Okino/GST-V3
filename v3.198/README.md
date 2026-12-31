# Generative Structural Theory v3.198 — Centered Residue Tests and the Tenth Laurent Coefficient

Preprint · Koji Okino · SD Lab LLC · 31 December 2026  
DOI 10.5281/zenodo.25788211  
Series repository https://github.com/Koji-Okino/GST-V3

## Scope

Section 2 determines how many coefficients can be tested by centered
multiplications and the lowering operator. Its sharp depth concerns all
weights in the coprime case. It also describes the maximum length of a
vanishing initial string for a monic candidate by a single line in a
complementary weight. Locating that line for all gaps remains open.
Section 3 proves the coefficient criterion through ten for all pairs in
the stated range. Section 4 counts possible exceptional sizes, with no
claim of finiteness. Section 5 rules out one allocation of row 5.
The count of 392 candidate profiles remains unchanged.

This preprint has not undergone external peer review. See ZENODO.md for
eight cited preprints and TENTH.md for the inequalities, certificate
format, signs, arithmetic bounds and shared assumptions of the two
field computations. The calculations rely on the cited reductions.
The repository URL points to the series. Check its version history for availability.

## Scope of the revision

The statement of ideal membership is defined separately from criterion (2).
Equation (24) uses membership in exactly this sense. In Section 5 the first
two quartics of [1, (34)] exchange roles and all three are divided by two.
Section 4 specifies the box in the uniform counting argument.
The differentiation bound holds for every pair. Its optimality for coprime
generators is a conjecture. Neither extra searches for equality nor any
index eleven computations enter the proof. The certificate table, finite
screen and both prime field calculations are unchanged.

## Reproduction

Use a clean extraction and preserve all names, directories and LF bytes.
Use Python 3.12 with assertions enabled, a C++17 compiler and a writable
temporary directory. The build environment used Python 3.12.16 and GNU
C++ 14.2.0. Set CXX to the compiler executable if it differs from g++.
Install the dependencies outside this tree.

~~~
python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
python -B code/replay.py --full
~~~

To check every extracted file against the archive in the parent directory use

~~~
python -B code/replay.py --full --archive ../GST_v3.198_distribution.zip
~~~

There are 35 files with SHA256SUMS.txt covering the other 34.
The driver checks the exact inventory and runs 10 checks. It compares
standard output with the logs in results after normalizing CRLF.
It uses two concurrent streams by default. The first runs both198 and
second198 in order. The second runs the remaining checks in sequence.
Set GST_STREAMS to 1 for a single stream. Set GST_RANK_JOBS from 1 to 8
(default 8) to control rank workers per stream. For a serial run set both
variables to 1. Compilers and executables write only to temporary locations.
Several minutes of computation and at least 1 GB of temporary disk space
are recommended. Runtime depends strongly on CPU, vector support and
concurrency. On platforms with RLIMIT_AS a ceiling of 1,050,000,000 bytes
per process is requested. The aggregate computation budget is
27,500,000,000 bytes. A per-process ceiling does not measure aggregate use.

## Checks

1. both198 recomputes 1,650,024 signed minors over the first field by two methods, with an entrywise comparison before elimination.
2. second198 checks all minors in the second field by the shifted method.
3. screen198 compares two enumerations and checks every certificate input and mask.
4. sample198 adds scalar comparisons in both quadratic bases on a reproducible sample.
5. moments198 recomputes nine pairs of determinants from the basic identity and checks 41 inputs in the defining ideal.
6. algebra198 tests the centered operator, kernels, strict inclusions and monic depths by exact integer linear algebra.
7. mix198 checks the rational exponents, group choices, determinant and polynomial coefficients.
8. star198 reconstructs the projection, determinants and resultants over the integers. It also compares ten specializations with the original sum of squares.
9. documents checks the English PDF, paper.tex, PROOF_ja.md, ZENODO.md and the numbered equations.
10. tamper198 checks file edits, deletions, an extra file, equation changes and a certificate change against the integrity checks. It operates in memory. The manifest does not authenticate itself against an adversary who can replace the entire distribution.

## Supplementary checks in this release

The moments198 check also computes the nine determinants at r <= 64
over the integers. Each matrix entry is multiplied by r!, so the
determinant is scaled by (r!)^30. The largest absolute value has
9,330 bits. All 18 reductions are compared with the scaled table
values. This test shares its contraction graph with the direct
moment test. It does not use the quadratic recurrence.

The star198 check also evaluates the original sum of squares at
23 x 19 x 2 x 5 x 6 = 26,220 arguments modulo 1,000,000,009.
It interpolates in z and a, constructs the two determinants,
and separates parity under inversion. It recovers P0, P1 and P2
by interpolation in t and s. The elimination compares the coefficients
of both integer resultants modulo this prime with those interpolated
from 254 and 459 Sylvester determinants. This uses the same identities,
normalizations, degree bounds and FLINT library as the exact check.
The integer elimination in Section 5 supplies the proof.

## PDF comparison

The distributed English PDF includes provenance information added after
typesetting. It is identical to the standalone English PDF.

~~~
656e9820d5ce3d3e668624bc3f1a67fad00a956f10ef2cca8297072ef2f42424  typeset
d062deba6a3b0919cf879f5e4d241684287856d00220a11591154a8f6349568a  distributed
~~~

For a fresh build use paper.tex in a separate directory, with pdfTeX, the
LaTeX format, UTC, SOURCE_DATE_EPOCH=1798675200 and FORCE_SOURCE_DATE=1.
Run three times.

~~~
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.198_EN paper.tex
~~~

Pass the fresh PDF path to python -B code/documents.py from the
extraction for a comparison of text, links and RGB at 100 and 200 dpi.
Use --strict with that path to require the typeset digest too. TeX versions,
font maps and format files can affect bytes. Replay does not require TeX.
