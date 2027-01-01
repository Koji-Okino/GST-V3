# Generative Structural Theory v3.205 — Stable Sets, Polynomial Deformations and a Boundary Correction for First Differentiation

Final distribution · Preprint · 1 January 2027 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25820738  
Series repository https://github.com/Koji-Okino/GST-V3

## Reproduction

In a clean extraction use Python 3.12 with assertions enabled. The
reference run used Python 3.12.16 on Debian 13. The pins below match
the public GST-V3 workflow inspected on 1 January 2027. The last
change shown for .github/workflows/verify.yml was commit
9a76bddb35f5362a2f1e10e566b03f5e38eee6ea. The workflow specifies Ubuntu
24.04 and Python 3.12 for v3.205. The local run checks the commands
and package versions on Debian. The socle205 check uses NumPy.

    5ed9a5c31a456501ee38edf5de486c8d7fc4cf0e33ea1bda0f16e96598d2c533  verify.yml

    python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.3.5 PyMuPDF==1.26.6
    sha256sum -c SHA256SUMS.txt
    python -B code/replay.py --full

To compare the entire extracted tree with the original ZIP, leave the
ZIP outside the tree and adjust its relative path if necessary.

    python -B code/replay.py --full --archive ../GST_v3.205_distribution.zip

The archive has 31 files with 30 entries in SHA256SUMS.txt. Use an
unchanged clean tree with LF text and no bytecode caches or other files.
The runner uses two workers by default. Set GST_STREAMS=1 to run them
sequentially. Each scientific program uses the adjacent limit.py to cap
its address space at 1,650,000,000 bytes where supported. Run with -B.
All eleven checks compare their output with the included transcripts.
Line endings on standard output are normalized for comparison.

## Scope and dependencies

This preprint treats a graded length inequality for numerical semigroups,
a target series for every step at f-q=M+pH, and a strictly positive
arithmetic correction precisely for M<=2p. The second correction is
the number of torsion summands in the family, which is still unknown
in general. Equality of lengths in a finite test has no implication for
unexamined parameters. At p=3 the uncorrected extrapolation from p=1,2
fails for every admissible M=6. It is not a theorem of v3.204.

The paper uses earlier results as listed in its six references. The
coefficient quotient and point filtration are explicit. Section 1
discusses the toric conjecture of Oblomkov and Yun. This preprint makes
no priority claim or claim to a general solution. All checks are internal.
No independent peer review, hosted workflow run or exhaustive novelty
search is claimed.

## Changes after review

The three theorems, two propositions and 46 numbered displays retain
their mathematical content. Section 5 specifies the lattice for the
height calculation. Section 7 corrects the weight count. Of 222 weights
in the ten Laurent runs, 171 are at or below the respective top weights.
The remaining 51 are zero weights used to stop the computation.
The scripts verify this split and now test basis completion on every
list. The cross-check requires the exact nine common degree lists and
313 coefficients. Three more calculations check the cyclic counts,
reflection, quotient dimensions and residue ranks. The workflow digest
above identifies the public file inspected for this revision.

## What is checked

- stable205 uses a cyclic recurrence with digit packing and compares
  7016 counts to Section 5. The large counts in a run
  should be read as exact integers. No quotient ranks enter this step.
- apery205 enumerates 826 points for ten generator lists. It compares
  the filtered ranks and Laurent ideal over the rationals, reflection,
  and basis completion. The last weight is included. The 55 rows of
  code/apery205.csv are deterministic labels for <6,7,9>. Run the
  script without options to check them. Use --write only in a copy.
- pair205 uses (45), the residue theorem of v3.184 and the dimensions
  from v3.189 Theorem 3. The modular basis checks use these dimensions
  as upper bounds. Ranks of G and E are computed over the rationals.
  Its 50 cases (43 with S<=37, 7 extra) all have M>=2p. The logs give
  1814 weights each for B,E,G, 1764 for Q1, and 3150 for C.
- laurent205 constructs multiplication tables by (42) for 17 lists.
  dense205 computes all weighted multiples in a monomial basis by (43)
  for 13 of the same lists. The scripts share the prime and gap counter.
  A modular rank gives a lower bound on relation rank. Theorem 1 and
  the gap count turn the upper bounds on quotient lengths into exact
  results. No assumption of flatness enters the upper calculation.
- cross205 reads the bundled transcripts, compares the 13 common
  Laurent vectors, matches 313 coefficients of C for nine lists with
  pair205 and recovers three additional Q1 series with M<2p via (24).
  A further check enumerates 85423 normalized sets for 53 triples and
  tests the signed sum (11) against 3091 fixed classes. It reverses and
  complements the missing-set bits through the largest hole. The runner
  separately regenerates every input log and requires exact agreement.
  The three additional Q1 series rely on Theorem 2.
- audit205 obtains the coefficient of z^M in the trace of A^H using
  Newton sums for the m by m matrix A[i,j] = [i+j<m] z^j with indices
  starting at zero. It compares all 7016 counts with stable205 and checks
  the characteristic polynomial at 135 integer specializations. This
  uses the same cyclic characterization. For reflection, shortest
  distances d[r] modulo the least generator bound the representatives
  x[r]. The conditions x[0]=0 and x[i]<=x[j]+d[i-j] (subscripts taken
  modulo the least generator) characterize normalized stable sets when
  x[i] is nonnegative and congruent to i. A sorted representative list
  is fixed under reflection up to translation exactly when opposite
  entries sum to its maximum. This checks all 53 triples and, separately,
  the ten small lists. These populations overlap.
- border205 uses the polynomial equations (4) modulo 65521. It merges
  equal monomial labels before reduction and compares upper bounds to
  the residue minima count. The upper and lower bounds agree for the
  62 distinct degree lists from apery205, pair205 and laurent205. They
  give 2527 coefficients through the top weights, 86335 classes and
  3209 fixed classes. The reconstruction of B, E, G, Q1 uses (17),
  (18), (24) and (46). This check and audit205 share the minima method.
- socle205 uses the top component of the two-generator quotient over
  the field of order 65537. For an element a of weight i padded by
  T^(F-v-1-i), the residue is the top coordinate of a times the
  coefficient of z^(F-i) in the reversed polynomial raised to v/e.
  The test uses v=q,q+M,q+H. It recovers all 50 vectors without (45).
  The known series of the two-generator quotient bounds the relation
  ranks. Fixed-seed row combinations accelerate elimination and each
  rank is checked, with fallback to the full matrix. Modular minors
  give lower bounds on rational ranks. The comparison shares the
  pairing theorem with pair205, whose E and G ranks are rational.
- documents compares both sources, 46 numbered equations, metadata,
  study transcripts and the PDF, including the literal command on page 22.
  tamper205 runs negative controls on in-memory copies. SHA256SUMS.txt
  detects changes but is unsigned.

No compilation or network access is needed during replay.
The English source is paper.tex, with a
Japanese proof in PROOF_ja.md. The series URL does not assert release of
this version. Keep changes and build directories outside the extraction.

## Distribution and repository

Extract the 31 files directly into v3.205/ with original filenames,
directory structure and LF line endings. Keep the archive outside
the version directory. The paper and verification materials
are licensed under Creative Commons Attribution 4.0 International
(CC BY 4.0). https://creativecommons.org/licenses/by/4.0/

## Rebuilding the English PDF

Copy paper.tex to an empty directory outside the extraction. Use pdfTeX
1.40.26 with Palatino and the packages in the preamble. Set the following
variables once, then run the pdflatex command three times.

    export SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 TZ=UTC
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.205_EN paper.tex

From the extraction root, substituting the actual build path, run

    python -B code/documents.py ../build/GST_v3.205_EN.pdf

The comparison checks bookmarks, text, external links with coordinates
and RGB pixels at 100 and 200 dpi on every page. With --strict a supplied
fresh build must also match the raw typeset hash. Exact bytes may change
with the TeX engine, packages or fonts. The distributed file may carry
additional storage metadata. The two SHA-256 digests are given separately.

Typeset PDF

    83f583803bb8d5c61efbc065064d13ba74591eef12149cf5ec23bf08a9621dba

Distributed PDF

    351b784408acfcede9d132be1baf2b940196b5c7693734a5587ffd8982f8db3d
