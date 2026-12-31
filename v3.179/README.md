# Generative Structural Theory v3.179 — Equality of Obstruction Ideals at Generator Excess Two for Five Binary Forms

Preprint • Final distribution • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25721042

GST_v3.179_EN.pdf contains 29 pages, four theorems, two lemmas, one corollary and 53 numbered displays. The source is paper.tex. PROOF_ja.md contains the Japanese proofs. ZENODO.md gives the deposit fields and six direct references.

## Results and limits

Page 2 defines the degree conventions. Notation is local to each section.

1. Pages 3–14. In the marked incidence over an algebraically closed field of characteristic zero assume rank four, g < A and b > 0. For a block with e + 1 generators the last index is at most e + 2. Equality of obstruction ideals follows at total generator excess at most two, without an upper bound on the degree. Corollary 1 also treats several blocks at once. The case left at excess three is described on page 14.
2. Pages 15–19. At gap six and residual degree four in degree fifteen, the profile 111223322423322 is excluded over the reals. Two candidate profiles remain. They are subject to the conditions of the preceding version. Realizability remains open.
3. Pages 20–24. With the profile, labels and source coordinates fixed, count geometric completions up to translation and common scaling. Five choices at bound seven drop to six. Two other choices at seven require two distinct fibers of a cubic map.
4. Pages 25–28. For ID 2, the first of the three choices at eight, fixing either of two specified triples leaves at most four record pairs that could give eight completions. Up to source projectivity the locus has dimension at most one. The quartic tests pairs. Acceptance requires the original octic and all split checks of v3.178, page 31. No claim of existence or uniform improvement at eight is made.

Page 29 gives open questions, the reproduction command and references. The scripts check finite steps and selected identities. The proofs also use prior theorems.

## Source and derived tables

Five files are byte copies from GST_v3.178_distribution.zip, SHA-256 bd3cdee0e3931e0e7cb98b9d24b4f4274f922374e6619c5ec2f06eafc221af58. The three TSVs ending in 178 came from results/. The other two files came from data/. The bounds in five177.tsv were unchanged in v3.178. Keep leading zeros in profile strings. Split order is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Each TSV includes one additional header row.

| Path | Rows | Contents |
| --- | ---: | --- |
| data/gap178.tsv | 458 | Two earlier exclusions and 456 inputs to this version |
| data/boundary178.tsv | 57 | Previous boundary candidates |
| data/five177.tsv | 5166 | Choices for 196 profiles |
| data/seven178.tsv | 50 | Stable ID, profile, observed records, bound, centers and grouping |
| data/minimum163.txt | 14 | Profiles at total real multiplicity two |
| results/gap179.tsv | 456 | One new exclusion marked real, 51 retained and 404 outside the residue test |
| results/boundary179.tsv | 56 | All 54 profiles at (12,8) and two at (15,4) |
| results/five179.tsv | 5166 | Previous and new bounds, stable high-bound ID where available and improvement method |
| results/seven179.tsv | 45 | The 42 choices with bound seven and three with bound eight |
| results/improvements179.tsv | 5 | IDs 35, 40, 45, 46, 50, split labels, centers and method |

The new exclusion is row 456 in data/gap178.tsv, row 56 in data/boundary178.tsv and row 455 in results/gap179.tsv, counting from one after the header. It is absent from results/boundary179.tsv. Thus 456 falls to 455 overall and 52 falls to 51 in scope. There are 191 survivors in degree twelve and 264 in degree fifteen.

## Reproduction

Tested with Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6. Run either command in a clean extraction with no extra files. For the second command keep the archive in the parent directory.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.179_distribution.zip
~~~

There are 41 files including 40 entries covered by the manifest and the manifest itself. The runner checks SHA256SUMS.txt and compares the output of eleven scripts with the logs in results/. The archive option checks every filename and byte against the ZIP. Keep assertions enabled. The limit is 27,500,000,000 bytes of address space per process on systems with RLIMIT_AS. On other systems apply an equivalent limit externally. PYTHONSAFEPATH=1 is supported. To regenerate the five tables in a separate working copy use python -B code/tables179.py --write.

| Script under code/ | Calculation |
| --- | --- |
| local179.py | Seven exact ranks in (17), the exceptional relation in (18), the two specializations and the trace coefficient difference |
| trace179.py | Socle functionals and (7) for the derivation of index three in 17 graded quotients over the rationals |
| small179.py | Supplemental rational matrix ranks via the power recurrence, covering 735 gaps and 120 exponent pairs |
| gap179.py | Four matchings, logarithmic derivatives, monotonicity and the reduced rational basis in (33) |
| witness179.py | Verifies the identity for H squared using arithmetic on polynomials |
| seven179.py | Plane incidences and projection counts for the five improved choices |
| fibers179.py | Coordinates for IDs 13 and 16 and two examples of projected pencils |
| eight179.py | Determinants (46), (50), exact divisions, degrees, gcds, both special planes and a norm check of (53) |
| line179.py | Second implementation of the line and exceptional plane tests modulo 2053 by pointwise interpolation |
| tables179.py | Checks all five inputs, regenerates the record choices from the inherited profile set and compares all five output tables |
| documents.py | Verifies metadata, paired displays, table links, typesetting and PDF contents |

For Lemma 1 the supplemental range is 3 through 8 for e, e < m at most 16 and positive gaps q at most 23. For Lemma 2 it is 3 through 12 for e and e < m at most 2e + 6. Both omit m divisible by e. The proof for all exponents uses only the seven finite ranks (17) in addition to the arguments in the text.

### Two local checks

The two exceptional multiplier relations are compared on page 12. The first test is the determinant 11/6 from [1, (18)]. The second is the difference −17/9 for both parities of s. The tests concern different coefficients and use different normalizations.

The separate trace check takes all coprime pairs with 3 ≤ e ≤ 6, e < m ≤ 13 and (e−1)(m−1) ≤ 36. At weight (e−1)(m−1) = f+1 the rational relation matrix has a one-dimensional right kernel when its rows are the monomial multiples of the generators. A nonzero kernel vector defines the socle functional up to scale. The derivation in (10) raises weight by two. Thus the only relevant input weight for (7) is f−1. All 404 monomials at this weight across 17 pairs satisfy the identity. Both sides vanish in one case. This finite calculation supplements the proof on pages 5–7.

### Polynomial certificate for Theorem 2

The ordered inputs numbered 0 through 5 are the three coefficients of the remainder and the three coefficients of the difference in the order given after (33). The normalization uses monic A, B_* = −A(−t), M = t²−2t+a and S = A²+HM³.

| Input indices | Polynomial | Coefficient degrees in t |
| --- | --- | --- |
| 0, 1, 2 | R mod B_* | 0, 1, 2 |
| 3, 4, 5 | S − (t²−6t+z)T | 4, 2, 0 |

Each row of results/identity179.json appends one polynomial to the list. Its entries are pairs [index, multiplier]. A multiplier is a sparse list of [exponents, rational coefficient] in variable order c, b, z, a, H. Multiply each earlier polynomial by its multiplier and sum the products. All 57 rows can be evaluated directly, with final value H squared. The verifier obtains its own six input polynomials by convolution and monic division. It does not use the basis calculation in gap179.py.

### Degree and specialization checks for Theorem 4

For each sign, fraction-free elimination gives (50) over the integers up to sign. The sign is immaterial to the zero set. For (53) only the specialization of the resultant on (52) is needed. At all 1009 points its value is also checked by multiplication on the four-dimensional quotient. The use of a degree-preserving line, the formal degree correction, and the separate planes are explained on page 28. A finite sample alone would not justify the dimension conclusion.

### Interpolation on a second line

The common-divisor argument uses preservation of the total degree of each Z, as shown in (53). It imposes no such condition on B. The four congruences and all original split conditions still have to hold for an actual completion.

For an additional check use (a,b,c) = (u+1,2u+3,3u+5) modulo 2053. The script line179.py constructs J and K by evaluating the two remainders on the four basis vectors. It uses the characteristic polynomial of −K⁻¹J for F, solves for the adjugate column by comparing coefficients in k, and reduces powers of t separately. It divides the determinant by the known factors in (50) at regular points. This implementation uses the same necessary conditions as the proof.

On this line a coefficient of t^i in the unreduced pencil has u-degree at most 6−i. Reduction modulo a monic quadratic with affine coefficients adds at most i. Hence the entries have degree at most 6. The determinant divided by the linear c has degree at most 23, and the adjugate entries have degree at most 18. The scaled remainders in (51) give G degree at most 12·18+12 = 228 in u. The twelve factors of the adjugate column come from the two powers of S and the six and four reduction steps. The extra bound of twelve allows one c at each step and one affine coefficient in each input. The resultant of formal k-degrees 4 and 36 therefore has u-degree at most 36·23+4·228 = 1740.

There are 2047 regular values with c, both pair resultants and c²+1 nonzero. Newton interpolation uses the degree bounds 18, 16 and 1740, respectively, and the script compares the resulting polynomials with all 2047 values. The observed degrees are 18, 16 and 687 and both gcds are one. The two exceptional reductions c = 244, 1809 are checked at (a,b) = (7,11) for each sign.

## Rebuilding the PDF

Copy paper.tex to two clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.179_EN paper.tex
~~~

The comparison separates page content from the binary file produced by the compiler. For strict comparison use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching packages and fonts. From this extraction run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.179_EN.pdf ../B/GST_v3.179_EN.pdf
~~~

Each fresh build passed to documents.py is compared with the distributed PDF by text, URI links and RGB pixels at 100 and 200 dpi on all 29 pages. The strict option also checks the hash of the fresh build before provenance metadata was added to the distributed PDF. A different engine version, including pdfTeX 1.40.25, can change the binary hash even when all page comparisons pass. For a content check across installations, run the following command.

~~~sh
python -B code/documents.py ../A/GST_v3.179_EN.pdf ../B/GST_v3.179_EN.pdf
~~~

A content match alone does not certify a byte match. The standalone PDF and the PDF in the ZIP are identical.

| Object | SHA-256 |
| --- | --- |
| Both original builds | ab675b30698551b73a7c667f280b8a2dfc3120561f95ed1a0481722c91c14fb2 |
| Distributed PDF with C2PA metadata | ed64d09c1fd6849018dbf6e328e3a45cd73f8a8c2fc9038172ddd7c5a35af343 |
