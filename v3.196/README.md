# Generative Structural Theory v3.196 — Tensor Products of Rectangular Quotients and the Eighth Laurent Coefficient

Final distribution · Preprint · Koji Okino · SD Lab LLC · 31 December 2026  
DOI 10.5281/zenodo.25784011  
Series repository https://github.com/Koji-Okino/GST-V3

## Results and limits

Under the assumptions of Section 1, Theorem 2 gives two sufficient bounds, one for each generator. The new bound on m is (3n²+15n+2)/2 for n=h−1. Neither optimality nor the unrestricted criterion beyond index eight is established. Theorem 1 is a necessary tensor test with a counterexample to its converse. Theorem 3 treats the eighth index independently of both new bounds. The first three pages of Section 4 give the proof. The fourth is a diagnostic comparison. At index nine, 707562 cases remain after the stated screens and no rank tests at this index are asserted.

Theorem 4 counts sizes passing a necessary condition. Theorem 5 imposes a further condition on a putative zero. The known size-one exception is retained. Theorem 6 proves finiteness of normalized quadratic maps in row 11. The six residual stars and the 393 profiles remain open. The paper relies on the eight previous preprints identified in ZENODO.md. This preprint has not undergone external peer review.

## Changes since research draft 01

The six theorems, Proposition 1, Lemma 1, all 43 numbered formulas and the certificate table are unchanged. Page 5 identifies the common kernel of all substitutions restricted to polynomials in the first mean. Pages 2, 9 and 12 clarify local notation, the separate specializations in (17) and the deduction of m′ > e from (22) for every n ≥ 8 in that range. Pages 28 and 29 distinguish the two gcd calculations and specify the four excluded values of v. The abstract states the limits of the two bounds and the scope of the counting result.

The initial review covered the draft. For this distribution the same-prime check also compares all 122,749,605 entries. The tensor and star checks now cover the first-mean cutoffs and the six coefficients of the earlier curve. The descent code checks the strict inequality from (22) on all 142,995 states. These are internal checks.

## Reproduction

Use Python 3.12, C++17 and a writable temporary directory. The tested environment used Python 3.12.16, GNU C++ 14.2.0, python-flint 0.9.0 and PyMuPDF 1.26.6. Install dependencies outside the extraction. Set CXX to a compiler executable if g++ is not on PATH. Use a clean extraction with unchanged file names, bytes and LF endings. Keep assertions enabled.

~~~
python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
python -B code/replay.py --full
~~~

For an optional byte comparison with the original archive use

~~~
python -B code/replay.py --full --archive ../GST_v3.196_distribution.zip
~~~

After installation the replay needs no network access. The working ceiling is 27500000000 bytes. The runner schedules at most three checks at once. Where supported, limit.py caps the address space of each process at 3800000000 bytes, inherited by child processes. This is not an aggregate memory monitor. Allow several minutes for the three complete determinant runs. For lower concurrency run the individual scripts in sequence. The extraction must be trusted before running code. SHA-256 checks for changes against a manifest do not authenticate the source.

## Contents and 13 checks

The 39 files include the standalone English PDF, paper.tex, PROOF_ja.md, ZENODO.md, this guide, EIGHTH.md, the table data/cert8.tsv, the sources in code, the expected logs in results and SHA256SUMS.txt. The main command checks the inventory before executing the tests. It compares each standard output with its log after CRLF normalization.

1. rank8.py rebuilds the greedy row masks and first residues from the seven input columns using rank8.cpp.
2. other8.py checks the same minors with other8.cpp, another quadratic recurrence specialization, another derivation and a second prime.
3. same8.py runs both programs together over the first prime. It compares all 17 × 15 entries in each case before elimination, checks the recorded masks against the first algorithm and verifies every signed determinant against the first column. Both implementations use the same input list, the pairing and some recurrences. See EIGHTH.md for formulas and machine bounds.
4. ideals196.py computes 50 direct rational ideal tests from the defining coefficients for h=8. It uses 9 to 12 for e, e<m<=16, m<q<=17 and coprime generators. It makes no use of residue recurrences.
5. star196.py constructs both curves over the integers, checks the gcd 16 of six coefficients in Z[v], checks the gcd 1 of the two curves in Z[v,w] and computes the four pairs of local orders.
6. ranges196.py compares two lists at each of h=8 and 9 and applies the extra filters. At h=9 it uses D_8=157. No rank claim for h=9 enters the replay.
7. bounds196.py compares closed and iterative descent on 142995 states for n from 8 to 20. The additional samples of estimates through n=10000 and dyadic assignments through weight 40 are diagnostics.
8. tensor196.py checks the kernel inclusion of Section 2 on 32 small mixed inputs and weights 0 through 10. It computes the complementary moment matrix B by [6, (9)], the matrix C of the free substitution and rows J of the tensor relations. For source rows the exact rank of the block matrix with rows (B,C) and (0,J) must equal rank B plus rank J. For all 150 partial node choices it also checks the rectangular top powers and the next powers by rational ranks, then verifies the common cutoff and nonzero top moment on each input.
9. mix196.py verifies the exponent calculations, the polynomial identity for d through 16, residue calculations for d through 12 and 93 full scaled scalar evaluations for d=1 by the recurrence in [4, (53)–(54)].
10. screen8.py compares two enumerations with the table and checks the exceptional row masks.
11. moments196.py expands the centered powers and computes 32 rational determinants for r through 48 from the basic polynomial moments of [6, (9)]. Each signed determinant is reduced modulo both primes. It also checks all 139 records through r = 60 by the shifted columns of EIGHTH.md using [8, (5)] directly. The two sets overlap. No quadratic recurrence is used.
12. documents.py checks metadata, the 43 numbered displays in both languages, PDF structure, text and all external link targets.
13. tamper196.py tests controlled in-memory changes to files, equations and the table header. It does not edit the extraction.

## PDF build and provenance

SHA256SUMS.txt covers the 38 files other than itself. The first digest below is for the distributed PDF. The second is for the build before Library storage. The two files have different provenance metadata. The strict comparison separates the original build digest from text, link and rendering checks.

~~~
b1ad349eccdec02e0ea65503b32e538470dda2ca1bcb7745960535307ddf739d  distributed
5441f5520545f79e1314b97c2b63871ccac318c91d10059992e0a97af3e9f7dd  typeset
~~~

For an optional rebuild, copy paper.tex to a separate folder. This build used pdfTeX 1.40.26 with the packages and fonts in the preamble. In that folder run the following in a POSIX shell. Repeat the last command until references stabilize.

~~~
export TZ=UTC SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.196_EN paper.tex
~~~

From the extracted root pass the new PDF path to python -B code/documents.py to compare all text, external links and RGB renders at 100 and 200 dpi. Add --strict to check the original build hash. TeX engine versions, format files and fonts can affect the build. The regular replay needs no TeX installation. The build used a locally generated pdflatex format and font map from the installed TeX Live packages. A different build may fail the optional byte check even if the page comparisons pass.

## Rights

Refer to the license on the Zenodo record for the scope of reuse. For material under CC BY 4.0, see https://creativecommons.org/licenses/by/4.0/. This archive grants no additional software license.
