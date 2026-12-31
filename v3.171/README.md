# Generative Structural Theory v3.171 — Finite Recovery of Five Binary Nonics from Five Quadratic Records and Rigidity at Prime Gaps

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25707328

The English paper is GST_v3.171_EN.pdf. It has 37 pages, seven sections, seven theorems and 59 numbered displays. The TeX source is paper.tex. PROOF_ja.md gives the Japanese proof. ZENODO.md contains the deposit fields and seven direct references.

## Results and scope

- Sections 1–2, pp. 2–14. For 196 profiles all 5,166 choices of five recorded splits have finite geometric fibers. The upper bound is 12, with bound one in 1,135 cases. The field degree of each normalized completion is bounded by its table entry. The proof includes moving the parameter through a pencil and removing the recorded factors before specialization. It allows repeated roots. No positive lower bound on the fiber size is claimed. Section 2 also treats the loss of profile or matching information among the fourteen minimum candidates.
- Section 3, pp. 15–19. Real cyclic order excludes one parity orbit in graph III at gap two. In degree 35 ten orbits pass the stated necessary tests.
- Section 4, pp. 20–24. In degree 32, six triangle matrices of size 22 × 3 or 23 × 5 isolate the realizations. A separate interpolation cut has three steps in graph III. The new total upper bound is 3,364,911,391,995,496,947. Existence is open.
- Section 5, pp. 25–30. For the disjoint profile at real multiplicity two the bound is four per normalized triple modulo the two exchanges, or sixteen labelled tuples up to scale. The earlier dimension bound one remains. Real multiplicities two, four and six remain open.
- Section 6, pp. 31–35. The tangent formula requires fixed multiplicities with three marked roots fixed, g < A and b > 0. For real rank four, prime g and n > 4g, finiteness holds for fixed n and g up to translation, scale and source projectivity. The length-two conclusion on p. 34 has an additional order hypothesis.
- Section 7, pp. 36–37. Scope, open problems and references.

## Data and conventions

All three inputs data/minimum163.txt, results/choices170.tsv and results/charts170.tsv are byte-identical to their copies in GST_v3.170_distribution.zip (SHA-256 664467f580ce630f95371c4758982d6e749f4722c0a0832deb06437f5c447581). The earlier theorems and the selection of the inherited profiles are inputs. The scripts reproduce the new finite calculations and check selected identities. General proofs are in the paper.

Read profile and sign strings as text, preserving leading zeros. The profile order in (2) is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. The five digits of a sign vector give the positive singleton degrees for labels 1 through 5.

In five171.tsv and choices170.tsv the observed field is an unordered set written in lexicographic order. For instance, 1,14,2,23,34 denotes the same set as 1,2,14,23,34. In five171.tsv the two orders differ in 240 rows. Compare the entries as sets.

| Table in results/ | Meaning |
| --- | --- |
| five171.tsv | One row per labelled profile and choice of five records. The selected centers a, b give N, m and the lower bound on r in (3). The columns r3, r4, r5 give the upper bounds at each allowed degree. Zero marks a degree outside the range. The last column is their maximum, minimized over usable pairs. |
| order171.tsv | Four graphs times 32 parity vectors. The conic column is the prior filter. Counts and masks are the possible numbers of real exceptional roots and the unions of visited edges in lexicographic pair order. A dash means no admissible walk. |
| local171.tsv | Seventeen signed orbits. The column source_positive is the key from charts170.tsv. The column positive gives the representative used for the frame, pair and six triangle bounds. The last column is d^r M^(7−r) in (35), with d denoting the interpolation degree bound d₀. |

### Choice of representatives in degree 32

The script enumerates 31, 15 and 31 positive-degree vectors for graphs I, III and IV. Residual graph automorphisms and simultaneous sign reversal give 5, 6 and 6 orbits. The bound depends on which label occupies the common vertex 5. For each orbit the script takes the minimum of (35) over its vectors, ordered frames of mixed labels and pairs of minimum weight. Ties favor the inherited vector and then its image under exchange of 4 and 5. For a fixed vector, ties are broken by the lexicographic order of the frame and pair.

Exactly three representatives change, all in graph I. They are 01112 → 01121, 10112 → 10121 and 11112 → 11121. The sum with the inherited representatives is 3,424,501,078,248,910,763. The optimized sum in Theorem 4 is 3,364,911,391,995,496,947. Each orbit contributes once. These numbers bound isolated solutions used to count classes and do not establish existence.

## Rational example

From the root of the extraction run the two commands below with normal Python path handling.

~~~sh
python -B code/example171.py
python -B code/fixed171.py
~~~

For profile 000002122322220 the first script uses the five quadratics in (23) and centers 34, 35. The basis is obtained by solving the ten linear congruences in increasing degree order, first component followed by second component. Interpolation modulo their product replaces the maximal minors in (10) by two rows enforcing the degree cap. The two gcds in (24) give the same parameter 36/31. The script checks the answer against all fifteen prescribed split factors of the example.

The second script takes the seven quadratic factors of that tuple. For all 21 ways to keep five, it uses the centers from five171.tsv, one of which is 23. The bound is one and the projected degree is four. By Theorem 2 any solution descends to the rationals. In particular the remaining linear split 13 is rational. The script tries its rational root candidates in the projected fiber and adds that order to both linear height systems. This suffices since twice seven minus four is less than eleven. The normalized answers coincide with the one recovered by the pencil. Both routines are specialized examples. The general finite algorithm of Theorem 2 is given as a proof.

## Reproduction

Use an empty directory for extraction. From its root run the following command.

~~~sh
python -B code/replay.py --full
~~~

To compare all extracted files with the original ZIP as well, run

~~~sh
python -B code/replay.py --full --archive ../GST_v3.171_distribution.zip
~~~

No network connection or prior archive is needed. Keep extra files outside the extraction. The manifest covers the other 31 files. Replay checks it, optionally compares all 32 files with the ZIP and runs nine checks sequentially against the logs in results/.

Use a trusted Python installation with assertions enabled. The test environment used Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. PDF extraction and rendering may depend on versions. Each computation uses a per-process address space limit of 27,500,000,000 bytes where RLIMIT_AS is available. Replay sets PYTHONUTF8=1, prepends the code directory to the child import path and resolves nonempty user PYTHONPATH entries before changing directories. For individual checks with PYTHONSAFEPATH enabled add the absolute path of the code directory to PYTHONPATH.

| Script | Reproduced checks |
| --- | --- |
| five171.py | Integer incidences, center pairs, degree ranges and all 5,166 bounds in (19). |
| example171.py | Rational example, two degree-twelve tests per split, all split gcds and the direct gcd of ten triple products. |
| fixed171.py | All 21 rational five-record sets of the same example omitting the cubic split. |
| unknown171.py | Loss of profile and matching, using all label permutations in (25). |
| order171.py | Cyclic orders, edge parities for all 128 vectors, local signs in (30) and degree filters through n = 56. |
| local171.py | Matrix sizes, representatives, frames and degree bounds for all seventeen charts. |
| disjoint171.py | Derivative, logarithmic rows, interpolation and the pencil of quadrics. |
| contact171.py | Contact bracket, degree identities, Wronskian and transverse pole calculation. |
| documents.py | Bilingual formulas, metadata, bibliography, inherited inputs, tables and PDF. |

## Typesetting and comparison

Use two clean directories outside the extraction, for example `../A` and `../B`. Copy `paper.tex` into each. Set SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC for every pass. Run this command twice in each directory.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.171_EN paper.tex
~~~

For strict verification use pdfTeX 1.40.26 with matching fonts and packages. From the extraction root run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.171_EN.pdf ../B/GST_v3.171_EN.pdf
~~~

In strict mode each supplied build must match the SHA-256 of the original two-pass TeX output. Both modes compare all 37 pages of each build against the distributed PDF by extracted text and by RGB values at 100 and 200 dpi. With a different TeX installation, omit `--strict` for the text and rendering checks alone. A different engine or font version may give the same text and pixels with a different binary hash. A match without strict mode establishes agreement only for the text and pixels.

| File | SHA-256 |
| --- | --- |
| Both two-pass builds, before provenance metadata | `abae7bf8e85f72adee2474c04f55ea6a862a2f30696431b0129ac588131e482c` |
| Distributed PDF, including provenance metadata | `f7d4e18e4316e9b381955c1d6f42fe23ae0879d170319c031b94159bd9fa492e` |

The distributed PDF contains C2PA provenance metadata added after typesetting. The standalone and enclosed copies of the distributed PDF are byte-identical. The manifest records the distributed hash. Use the first hash in the table to verify a fresh TeX build.
