# Generative Structural Theory v3.197 — Recovering Multiplier Ideals from Rectangular Quotients and the Ninth Laurent Coefficient

Preprint · Koji Okino · SD Lab LLC · 31 December 2026  
DOI 10.5281/zenodo.25784034  
Series repository https://github.com/Koji-Okino/GST-V3

## Results and dependencies

Sections 2 and 3 recover the multiplier ideal under the coprime gap hypotheses of Section 1. The number of lowerings is optimal for words formed with multiplications and the specified operator, measured on the top weight. The restriction on the coefficient tests in Section 2 remains a barrier to the general criterion. Section 4 uses the operator for two nodes of each type. Section 5 is independent of Sections 2 to 4. It treats all pairs through index nine and also the boundary at index ten. The remaining count for index ten is a finite input list, with no assertion about how many cases actually fail.

Section 6 concerns candidate sizes only. The size-one exception is unchanged and no new exception is asserted. Section 7 rules out row 11 for the specified real forms. The 392 remaining profiles are candidates. The paper uses the nine previous preprints identified in ZENODO.md. This preprint has not undergone external peer review. The numerical comparisons share mathematical inputs as detailed in NINTH.md.

## Changes since research draft 01

Theorem 1 specifies the allowed operations in the minimality claim. Theorem 2 explains how the test extends to all free means. Section 1 defines the parameters N and f explicitly. Sections 4 and 6 add a direct argument for the node kernel and a uniform bound for the factor ratios. Section 7 records the degree drops at both exceptional values of s. The star check asserts the three degrees before each affine gcd. The conclusions, 42 numbered displays and ninth-coefficient certificates are unchanged.

## Reproduction

Run in a clean extraction with unmodified file names and LF bytes. Keep assertions enabled. Use Python 3.12, a C++17 compiler and a writable temporary directory. The tested environment used Python 3.12.16 and GNU C++ 14.2.0. Set CXX to a compiler executable if g++ is unavailable. Install dependencies outside this directory.

~~~
python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
python -B code/replay.py --full
~~~

Optionally compare every extracted byte against an archive in the parent directory.

~~~
python -B code/replay.py --full --archive ../GST_v3.197_distribution.zip
~~~

The ZIP contains 41 files, including SHA256SUMS.txt covering the other 40. The driver checks the exact inventory, digests and certificate header before executing 14 checks. It compares each output with the corresponding log after normalizing CRLF on standard output. The default uses three independent streams. Each of the two long streams runs at most three rank workers. The third runs the smaller checks serially. Set GST_STREAMS=1 and GST_RANK_JOBS=1 for a serial run, or vary each from 1 to 3. The calculation budget is 27,500,000,000 bytes. On platforms supporting RLIMIT_AS the scripts cap each process at 1,050,000,000 bytes, inherited by compiler and rank children. This is not an aggregate memory measurement. The replay may take several minutes.

## Guide to the checks

1. rank9 checks the first field and the greedy row choice on all 707,562 cases.
2. other9 tests the selected minors over the second field by the shifted recurrence.
3. same9 compares the entire two matrices in the first field in every case, before elimination. All masks and signed determinants are checked. See NINTH.md for the shared identities and bounds.
4. screen9 rebuilds the input list by two enumerations and verifies the masks.
5. moments9 uses a direct moment recursion through weight 60, compares a reproducible sample and checks 24 cases by the defining ideal.
6. recover197 tests the top identity and compares the kernel of the commutator test with that of the residue pairing over the rationals.
7. binary197 verifies Proposition 1 by direct rectangular reduction and computes the example in (21).
8. square197 uses the two conductors and the lowering operator, separately from the rank certificates.
9. ten197 computes the boundary for index ten. Its full output is the table in results/ten197.log.
10. next197 enumerates the remaining range in two ways and compares the 120 boundary inputs as sets.
11. mix197 checks exponent arithmetic and primitive polynomial congruences. Finiteness of the candidate set is open.
12. star197 constructs the polynomials in Section 7 from scratch and uses exact interpolation and gcds.
13. documents checks the preprint, metadata, all 42 numbered displays in both languages and the PDF structure.
14. tamper197 checks detection of single file changes and deletions, extra files, table header mutations and altered formulas, all in memory.

## PDF comparison

The single English PDF is identical to the PDF in the archive. The stored copy includes file provenance data added after typesetting.

~~~
2c90e3ec3a042ad8e49f55f75c56879a61e38a4704c5b05f7f11a58df5e302c0  typeset
27f5314d089e303d8a6fb4ecd1cadc204cbc8926f4497e177d15d154304240b6  distributed
~~~

Copy paper.tex to a separate directory for a fresh build. Use pdfTeX with the LaTeX format, UTC, SOURCE_DATE_EPOCH=1798675200 and FORCE_SOURCE_DATE=1. Run three times.

~~~
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.197_EN paper.tex
~~~

From the extraction, pass the fresh PDF path to python -B code/documents.py to compare all page text, external links and RGB renders at 100 and 200 dpi. Use --strict with a fresh build to require the original typeset byte digest as well. Format files, font maps and TeX versions can affect the bytes. The regular replay needs no TeX installation. The Japanese proof is PROOF_ja.md. The repository address identifies the series. The series link does not certify that this version is online.
