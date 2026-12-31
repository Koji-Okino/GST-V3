# Generative Structural Theory v3.182 — Residual Degree at Least Six for Real Binary Forms of Degree Fifteen at Gap Six

Final distribution • Preprint • 2026-12-30  
Koji Okino • SD Lab LLC • ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25741470

## Results and scope

1. Pages 2–6. In the real rank four problem with n = 15 and g = 6, the residual degree is at least six. Proposition 1 bounds the real parts of poles for a quintic in the specified family. The proof excludes profile 111224422422330, leaving 453 candidates in degrees twelve and fifteen together. The existence of any boundary case is open.
2. Pages 7–12. For nonics of triple gcd degree 18, Theorem 2 lowers eight bounds from seven to six. Corollary 1 and (27) constrain three other choices with bound seven. Attainment of the bounds remains open.
3. Pages 13–17. Theorem 3 addresses dependence of the fourth Laurent coefficient in a graded quotient. It settles the noncoprime case for gaps above m and supplies recurrences for two coprime families. The mixed difference e + m does not suffice for dependence. A general converse for coprime exponents and equality of obstruction ideals beyond generator excess three are open.

The English PDF, paper.tex, PROOF_ja.md and ZENODO.md form the final distribution. The page guide refers to the PDF. All 42 numbered displays are paired with the Japanese proof. The argument uses earlier results as indicated below. No external review is implied.

## Replay

Start with a clean extraction. Keep any new output and the ZIP itself outside that directory. Use a trusted Python installation with assertions enabled. The reference environment has Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6. All numerical checks use exact arithmetic. Code loads limit.py by absolute path. On systems with RLIMIT_AS this imposes a 27500000000 byte per-process ceiling or a lower existing limit. On other platforms use an equivalent external limit.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.182_distribution.zip
~~~

The first command verifies the exact SHA256SUMS.txt manifest and compares ten outputs to the logs in results/. The second also compares every file to its archive entry. Hashes check consistency with the supplied material. To repeat the central calculation alone, run

~~~sh
python -B code/poles182.py
python -B code/grid182.py
~~~

| Program in code/ | What it verifies |
| --- | --- |
| poles182.py | Equations (5), (7)–(10), exact division and positivity of 56 integer coefficients, actual degrees of the determinant and grid divisor signs |
| grid182.py | Separate Sylvester determinant, rational interpolation and exact identity on a 31 by 16 grid with the degree bound on page 5 |
| census182.py | Five input digests, split sums, residual degrees, two profile tables and the inherited subset of 784 choices |
| seven182.py | Records regenerated from 196 profiles, indicator tests (17) and (24), updated bounds and three tables |
| vectors182.py | A second derivation of all eleven choices in (17) and (24) from label differences, with recomposition of the indicators |
| lift182.py | Sign and scale conventions, translations, both polynomial bases, the adjugate, a common linear factor over arbitrary rings and the square in (27) |
| fourth182.py | Rational identity (37), direct expansion at four examples and the nine by nine minor from (42) |
| ranks182.py | Supplementary original-variable rational ranks at 33 triples, for each of the first four coefficients |
| alternate182.py | Residue recurrence for (37), direct multinomials for (42), 132 rank comparisons by integer elimination and the eight mixed cases on page 17 |
| documents.py | Document fields, displays, coefficient table, references, classification counts, logs and PDF contents |

The profile and record programs apply the exclusions proved in the paper. The algebraic checks use the same mathematical starting hypotheses as the text. The finite ranks are supplementary. Each line of ranks182.log before the summary gives e, m, q, the four rank increments and the four pairs of ranks before and after adding the coefficient in its own weight. The ranks are computed by differentiated series expansion and exact linear algebra. Run poles182.py, census182.py or seven182.py with --write only in a disposable copy to regenerate the corresponding TSV files.

## Verification notes

- In (10) the sign of the leading coefficient for the proposition comes from (8). On the interpolation grid only nonvanishing is needed. The 16 values at w = 1 are negative. The remaining 480 are positive by expansion at w = 2, p = 9. The degree bound is applied before division.
- In (19), (22) and (26) the local calculations on C retain its full multiplicity. At a double point the residue class of a local parameter has square zero. The basis argument uses a determinant which is a unit in that ring.
- The program vectors182.py starts from the ID, degree profile and recorded splits in five180.tsv. It derives the centers and the central direction, then checks the five entries of each indicator modulo constants. The columns D1,D3 in its log list the two translated height pairs. For (24) the first pair suffices because the two pairs agree.
- For the last paragraph of page 17, alternate182.py enumerates by the product (e - 2)(m - 2) and ranks182.py enumerates by q. Both compute the two ranks in weight q + 4. They use different expansions and elimination methods. The finite cutoff does not prove a converse.
- The six cited editions were replayed with their own manifests (233 digests, 66 checks). Their cited statements and the hypotheses used here were checked against the corresponding sources. The inherited bounds and all earlier reductions have not been rederived from first principles.

## Inputs and tables

Source archive GST_v3.181_distribution.zip, SHA-256 ad21064f8130b6b004fe2942d15b03f5761915f847c248b36b9c0ea020cd967b. The four TSV inputs in data/ are copies of its results/ tables and minimum163.txt is a copy of its data/ file. limit.py is inherited unchanged. v3.181 retained v3.180 column names and bounds. In the input gap180.tsv the status real is a prior exclusion. The new table lists surviving candidates only. The status outside denotes A below five. The ordering of the ten edges is 12,13,14,15,23,24,25,34,35,45.

| Table in results/ | Rows | Meaning |
| --- | ---: | --- |
| positive182.tsv | 56 | Coefficients of the shifted factor F on page 5, indexed by i,j |
| gap182.tsv | 453 | 191 and 262 candidates in degrees twelve and fifteen |
| boundary182.tsv | 66 | 54 with n = 12 and E = 8, 12 with n = 15 and E = 6 |
| five182.tsv | 5166 | Previous and updated bounds with stable IDs where applicable |
| seven182.tsv | 32 | 29 choices with bound seven and three with bound eight |
| improvements182.tsv | 8 | Changed IDs with central split, simple split, height swap and outside order |

## Direct dependencies

Use the references in ZENODO.md. The replay is self-contained. The geometric and algebraic reductions use the following prior results.

- [1] v3.181, Theorem 2, (30)–(36) and their proofs for the quintic, Theorem 3 and pages 23–24 for the plane of rows and the minor degrees, and the derivation immediately before (5) for coefficient extraction.
- [2] v3.180, Theorem 2 for the last profile, and Section 1 for the power recurrence, the third coefficient and the polynomial deformation.
- [3] v3.179, Section 1 and Lemma 1 for the gap and socle properties and the second coefficient.
- [4] v3.178, (31)–(33) and Proposition 1 for the cubic graph, distinct parameters, separate marks and two projectivities.
- [5] v3.177, Theorem 1 for the real degree twelve row.
- [6] v3.176, Theorem 1 for the previous interval in degree fifteen and Section 3 for the first coefficient at coprime gaps.

## Rebuilding the paper

Copy paper.tex into clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798588800, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run twice

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.182_EN paper.tex
~~~

Run either comparison below from the ZIP extraction. Both check all pages for identical extracted text, URI targets, link locations and RGB pixels at 100 and 200 dpi. The second also checks the original build hash. For binary reproducibility use pdfTeX 1.40.26 with matching packages and fonts. Other environments, including pdfTeX 1.40.25, can produce a different hash even if page contents match. The content comparison is available without --strict.

~~~sh
python -B code/documents.py ../A/GST_v3.182_EN.pdf
python -B code/documents.py --strict ../A/GST_v3.182_EN.pdf ../B/GST_v3.182_EN.pdf
~~~

The standalone PDF and the one included here have identical bytes. The stored PDF carries C2PA provenance metadata.

| PDF | SHA-256 |
| --- | --- |
| Original two-pass build | 975a2f0c9e939abc1cff10202d5dcec7ccd1aba14020c86d51c5e712488844a3 |
| Stored copy | d69a68bcf4e26c52131fecc84421ea6ce6ed4f0ec50aae079abdb734a97ef9f3 |
