# Generative Structural Theory v3.195 — Quadratic Bounds and Complete Tests for the Sixth and Seventh Laurent Coefficients

Final distribution · Preprint · Koji Okino · SD Lab LLC · 31 December 2026  
DOI 10.5281/zenodo.25783939  
Series repository https://github.com/Koji-Okino/GST-V3

## What is proved

Under the assumptions of Section 1, the criterion holds for every h from 2 to 7. For general h a sufficient threshold on m is the floor of 16(h+1)^2/3. Optimality and the unrestricted criterion for higher indices are open. The two other problems give necessary conditions. New mixed scalar zeros would have size above 10^12. The equation for row 11 restricts maps and leaves realization open.

## Changes since research draft 01

The statements and all 55 numbered equations are unchanged. The abstract distinguishes the constructed quadratic thresholds from the open question of linear growth. Sections 1 to 4 clarify notation, the free moment substitution, the two-row implementation and the normalization before modular reduction. The table on page 15 totals 215,967 cases, of which 341 are pure. Sections 5 and 6 specify the odd primes and the meaning of the constant gcd. Four additional checks are listed below as items 10 through 13. The draft review preceded these edits.

The 33,090 cases from v3.194 form a subset of the sixth list. The arithmetic density estimate counts possible sizes passing a necessary test. It does not establish the existence of a new exceptional rank. At residual degree eight, the row 11 constraint is necessary. The 393 profiles remain open, with 51, 221 and 121 at residual degrees 8, 10 and 12. All six stars are in the first group. No eighth-coefficient rank test is claimed here.

## Reproduce the results

Use a clean extraction. Write logs and temporary files outside that tree. Python 3.12.16, python-flint 0.9.0, PyMuPDF 1.26.6 and GNU C++ 14.2.0 were used on Linux. These versions describe the build environment. A C++17 compiler named g++ on PATH or specified by CXX is needed. TeX is optional. In an environment outside the extraction, install the two packages, then run from the extracted root.

~~~
python -m pip install python-flint==0.9.0 PyMuPDF==1.26.6
python -B code/replay.py --full
~~~

With the original ZIP one directory above, use the following command for a byte comparison as well.

~~~
python -B code/replay.py --full --archive ../GST_v3.195_distribution.zip
~~~

Do not use Python optimization or disable C++ assertions. The runner checks the file list and manifest before launching 13 checks, at most three at a time. They compare normalized stdout with the thirteen supplied logs. The original files use LF, including the tables. Keep their bytes unchanged. Code applies a per-process address-space limit of 3,800,000,000 bytes where RLIMIT_AS is available. The overall computing budget is 27,500,000,000 bytes. The address limit is inherited by the compiler and matrix program on Linux. Allow at least 300 MB of temporary disk space for the matrices. Run times depend on hardware.

## Contents and tests

The 47 files comprise six documents, the manifest, nineteen source files in code/, eight inputs in data/ and thirteen logs in results/. The English paper and its source are accompanied by PROOF_ja.md, this README and ZENODO.md. CROSSCHECK.md derives the supplementary verification method. The preprint has 28 pages, six theorems, one proposition and 55 numbered displays. The Japanese proof has 762 lines.

1. quadratic195.py computes the thresholds by two partition optimizations and compares recursion with all descent depths. The 34 exclusions from the enlarged cap alone are a diagnostic on the earlier table.
2. rect195.py checks 48 rectangular quotients over the rationals from their defining ideals. These are examples supporting Section 2.
3. screen.py enumerates the terminal cases in two orders with equivalent integer inequalities. The proof of Section 4 uses the older cap. Its sixth list includes the full previous list.
4. ranks.py compiles pair.cpp, compares both computations of every entry and verifies every selected determinant by finite field and integer arithmetic. For each index the log hashes the ASCII lines consisting of e, m, q followed by the full matrix in row order, with single spaces and an LF terminator.
5. ideals.py builds the defining Laurent coefficients by multinomial expansion and tests ideal membership by exact integer ranks over the rationals. These 420 small checks are separate from the residue method.
6. mixed195.py compares 612 rational coefficients and exhausts the prime-power exclusions of Section 5 using integer congruences. It does not loop through one trillion sizes.
7. star195.py verifies the projectivity, the cubics and the integer resultants. It computes the second resultant directly and by pairing opposite roots.
8. documents.py compares numbered displays, reference and metadata fields, the PDF and selected counts. Its optional arguments allow comparison with a fresh build.
9. tamper195.py changes and removes every file in memory, edits each displayed equation separately and jointly, and changes TSV headers with a recomputed manifest.

10. cross195.py compiles cross195.cpp and verifies all 215,967 recorded determinants modulo 65537. The same selected minors are nonzero modulo 1000000007. The second modulus checks nonvanishing, not equality of residues across fields. Both runs cover all 214,566 cases above weight 60 and use the same supplementary program.
11. legacy195.py compiles legacy195.cpp, adapted from center194.cpp in [1] to use the current row lists and all five indices. It recovers 1,401 selected determinants at r <= 60, including 384 at r <= 40, using the earlier centered recursion without (24).
12. newton195.py checks 612 coefficients for the same 66 polynomials as mixed195.py. It computes Newton differences at negative half-integers, integrates the kernel in (38) and compares the result directly with (42), before (43) and (44).
13. profiles195.py recounts the 393 input profiles and the six star rows. The table gap190.tsv is byte-identical to the one in [1]. The recount follows profiles194.py in that release. It verifies the classification of the input rows, leaving their realization open.

The runner and shared support are replay.py, integrity195.py and limit.py. All testing uses local data. No network access is required once dependencies are installed.

## Reading the certificates

Each cert3.tsv through cert7.tsv row gives e, m, q, i, j, r, k, mask and det. Use Eq. (34) and the partition ordering on page 15. Bit zero of mask means the first row, and det is the least nonnegative residue of the selected determinant modulo 65537. A mask is a witness. Its choice need not be unique. All 215,967 determinants are nonzero. The C++ program evaluates the bounded remaining factors on a graph of earlier values with maximum residual weight 24. All base weights are at most 2346. It uses signed 64-bit intermediate arithmetic and modular reduction.

The files remaining194.tsv and control194.txt reproduce data/remaining194.tsv and results/center194.log from v3.194 (DOI 10.5281/zenodo.25783921). The latter supplies 845 control matrices from the previous recursion and a final count line. These data are used only for comparison. The two matrix paths in pair.cpp share the residue identity, the elementary recurrence, input triples and prime. The supplementary program shares the inputs, row masks and formulas (22) and (24), but changes the remaining derivation, partition generator and elimination. None of these checks constitutes external peer review. Prior results used by each proof are cited in the text.

## PDF build and provenance

SHA256SUMS.txt covers the 46 files other than itself. It uses the distributed PDF, identical to the standalone Library copy. The first hash below is for the distributed file. The second records the build before Library storage. Storage may add provenance metadata. The PDF comparison checks the rendered pages, text and links separately from the two byte digests.

~~~
586ad57573ff68cc306761edd0af1f68ab460cb52d5e539e7ff7fcf1db3d4c3e  distributed
0b7a8eaf82f5eb76a0e03e5a2031e1e7c1a9b6a5efaedf647d5f22b4a36070b0  typeset
~~~

For an optional build, copy paper.tex to a separate directory, then run the following in that directory under a POSIX shell. This release used pdfTeX 1.40.26 with the fonts and packages in the preamble. Repeat the last command until references stabilize.

~~~
export TZ=UTC SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.195_EN paper.tex
~~~

From the extracted root, pass a separate PDF path to python -B code/documents.py to compare all page texts, links and RGB renders at 100 and 200 dpi. Add --strict to require the original build hash. TeX engines, format files and font revisions can affect the output. The normal replay reads the distributed PDF and requires no rebuild.

## Rights

Refer to the license on the Zenodo record for the scope of reuse. For material under CC BY 4.0, see https://creativecommons.org/licenses/by/4.0/. This archive grants no additional software license.
