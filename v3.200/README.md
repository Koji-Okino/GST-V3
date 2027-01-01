# Generative Structural Theory v3.200 — Rectangular Power Series and the Top Weight of a Differentiation Cokernel

Preprint · 1 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25788270  
Series repository https://github.com/Koji-Okino/GST-V3

CC BY 4.0 · https://creativecommons.org/licenses/by/4.0/

**Replay requires Python with assertions, python-flint 0.9.0, PyMuPDF
1.26.6 and a C++17 compiler.** It regenerates the finite-field
transcripts in order and compares their SHA-256 digests. No large
transcript files need to be downloaded.

This preprint has not undergone external peer review.
The English source is paper.tex and the
Japanese proof is PROOF_ja.md. ZENODO.md contains the registration text.
The standalone English PDF is identical to the PDF in this archive.

## Scope

Theorems 1 to 4 have algebraic proofs. Theorem 1 gives the exact cutoff
for every exponent, including the exceptional grid. Theorem 2 gives a
lower bound on the top weight for M at most 2p. Theorem 3 gives the
entire series for M = p+3 and M at least 6, including the previously
known boundary M = 6. Theorem 4 replaces the finite independence
checks of v3.199 (47) with a uniform proof. Theorem 5 extends the
noncoprime criterion to 26 by a finite calculation, always with h < e.
The general top-weight upper bound and the general coprime criterion
at index 12 are open. The 14 triples in high.tsv do not settle the upper
bound in general.

## Reproduction

Use a clean extraction, LF file contents, Python 3.12 with assertions,
python-flint 0.9.0, PyMuPDF 1.26.6 and a C++17 compiler. The default is
g++, configurable by CXX. The compiler and executable use a temporary
directory. No network access or TeX installation is needed for replay
after installing the dependencies.

    python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

With the archive stored one level above the extraction, optionally run

    python -B code/replay.py --full --archive ../GST_v3.200_distribution.zip

The 39 files include SHA256SUMS.txt with the other 38 digests. The
driver checks the exact inventory, then runs 13 checks against the
recorded logs in results, normalizing CRLF in process output. By
default four streams execute. Set GST_STREAMS=1 for serial execution.
On systems with RLIMIT_AS the checks limit each process to at most
1,650,000,000 bytes of address space. A per-process limit does not
measure aggregate resident memory.

## What is verified

- documents checks the manuscript, bilingual numbering and normalized
  equations, reference strings, registration metadata, PDF outline and
  links. It checks both numerical tables and compares the example in
  the English source, Japanese proof and PDF with strip200 and example200.
  tamper200 tests detection of file edits, missing or extra files
  and equation edits in either or both languages. It tests each of
  the 14 dimensions separately in both sources, as well as the original
  two errors together. It also checks a table
  edit even after the manifest is recomputed. The checks assume trusted
  verification code.
- rectangle200 uses exact integer ranks in elementary coordinates and
  a second calculation in labelled variables. In addition to 2,962
  transposed operator tests, it applies the operators directly to the
  series on 162 grid points in seven further rectangles.
  tails200 tests the combined
  quadratic and cubic system by ordinary degree at weight 2C minus 3.
- high200 computes centered pairing ranks modulo 1000003. data/high.tsv
  gives H, M, p, q, complementary index n, cokernel weight, columns,
  rows used, observed rank and cokernel dimension. It also checks the
  witness at q+2 in Taylor coordinates. even200 checks all 106 even
  witnesses using the two interchangeable rectangle presentations.
  The exchange takes the polynomial U to the truncated power U^theta
  and the reverse operation raises it to 1/theta. The two tail conditions
  make these maps inverse.
- quotient200 works over the rationals using multiplication tables.
  It verifies six full series, and compares the first case with all
  monomial multiples in weights 0 through 31. strip200 uses integer
  matrices in 192 weights, then checks the leading coefficient in 229
  formal series.
- example200 uses (4) and integer matrices over the rationals. It
  computes the source dimension, rank of differentiation and centered
  image dimension in all 32 possible weights for (M,H,p,q) = (7,8,4,9).
  It uses neither (20) nor (21). The example on page 27 corrects weights
  9 and 11 to 1 and 2, giving total dimension 28. The top weight stays 20.
- factor200 compiles factor200.cpp, regenerates the complete oriented
  list and all 2,649,638 scalars at each of two primes, and verifies
  the normalized output stream against the digest below. It also
  reconstructs the input list by residues and compares 31,794 scalar
  residues using a different quadratic basis. The shifted comparison
  and the full run share the moment identities. During development the
  comparison exposed a missing division by the column index in the
  correction from the previous row. The corrected formula (56) and
  code retain it. All counts and the digest are from the corrected run.
- shift200 generates all 5,299,276 residues a second time in C++ with
  the shifted recurrence, unscaled columns and accumulated binomial sums.
  It compares its complete transcript to the same digest. This second
  run uses a different enumeration, ordered by A and B after enumerating
  gaps by residue. The theoretical moment equations are shared. The
  partition filtration used for the pre-quotient in (26) is the method
  in reference [6]. Its use with the extra remainder equations is
  explained in Section 4.
- betaH200 enumerates the semigroup by addition and computes the
  smaller of the two recurrence degrees from the two representations.
  It uses beta = H in v3.199 (37)–(38), so the first term in the
  zero-column recurrence vanishes. It expands Z_1 = Z_H + (H-1)x^2
  and restores the factorials to reproduce the full transcript.
  All three implementations share the moment identities, including
  v3.199 (53) for the odd cases.
- exact200 uses a Newton expansion and centered lowering instead of
  quadratic columns for the first case at each available r and orientation
  through r = 40. Its 260 integer tests on 32 factors overlap the
  shifted sample. It shares the centered recursion with high200.

An optional extension of the integer comparison covers all 920
oriented factors with r at most 40. It checks 9,981 integers, 19,962
reductions and a maximum absolute bit length of 303. The thirteen checks
above use the smaller sample specified in the paper.

    python -B code/exact200.py --extended

The full stream is regenerated in memory one line at a time. Each line
has H M Q cap followed by the first and second residues for l from 1
through cap in order. Integers are decimal, separated by one space,
with LF line endings. SHA-256 of this stream

    0c27e4fe0d393532d26c1760ec5c8fbac3c466fc8301b60e743ac1246078f8e1

## Optional typesetting check

Use pdfTeX 1.40.26 with the TeX packages in paper.tex and the matching
font maps. Copy paper.tex to a separate empty directory. On a POSIX
system set the following environment and run the last command three times.

    export SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.200_EN paper.tex

From the extracted root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.200_EN.pdf

This compares text, external links with coordinates and RGB rendering
at 100 and 200 dpi on every page. Add --strict to require byte equality
with the original typeset file, which depends on the build environment.
Storage may add provenance information to the PDF. Both SHA-256
values are recorded here.

Typeset PDF

    78f35bb6b99f05ab1f1bbcbae4b438f0a448af6c9686665ca31e938aed5642a0

Distributed PDF

    5b1468342f9bac31bc1433542b67cb2503e2a0e4482609af00e12960d7940a1c
