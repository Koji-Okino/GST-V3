# Generative Structural Theory v3.173 — A Sharp Uniform Degree Bound for Five Real Binary Forms and Recovery from Five Quadratic Records

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25707361

GST_v3.173_EN.pdf has 37 pages, five sections, five theorems and 58 numbered displays. The source is paper.tex. PROOF_ja.md contains the Japanese proof and ZENODO.md contains the deposit fields with five direct references.

## Results and limits

- Section 1, pp. 2–8. The differential in (4) gives a section of degree g minus six when g < A + 2 in characteristic zero. A residue estimate excludes smaller gaps in this range. The extra numerical hypothesis of Theorem 1 gives the bound on the unmarked critical divisor.
- Section 2, pp. 9–17. The sharp uniform lower bound for g in real rank four is four. In degrees at least twelve it is six or greater. In particular all gap two charts in degree 32 and the gap four locus in degree 64 are empty. Sharpness of six in large degrees remains open. Theorems 1 and 2 have direct proofs, including the saturated case at E = 0 and the graph and sign arguments on page 12. The enumeration records necessary conditions for 76 candidate profiles.
- Section 3, pp. 18–26. For nonics at d = 18 with fixed labels, profile and source coordinates, 1,278 bounds improve among 5,166 choices. The maximum bound is nine. All 58 previous bounds of eleven drop to seven. Of the fourteen choices with bound nine, eleven are certified by the triple condition and the other three by the disjoint condition. Whether nine is attained remains open.
- Section 4, pp. 27–35. For the marked incidence and fixed multiplicities in Theorem 4, the Laurent relations give the completed ring when H < A − g. Theorem 5 gives length bounds under additional hypotheses. The calculations in (58) concern local quotients and do not establish the existence of a global map.
- Section 5, pp. 36–37. Open questions and references. The real nonic cases of total real multiplicity two, four and six remain unresolved.

## Data and conventions

The two input files are byte copies of results/five172.tsv and data/minimum163.txt from GST_v3.172_distribution.zip, SHA-256 5c50284bc81be4a81ceb4cd89b81a57b25f6de17886afd69d066effa780621a9. The scripts rely on the cited mathematical results and the inherited profile lists.

Keep leading zeros. A profile lists degrees in the order 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. The three tables in results/ are tab separated with a single header line.

- low173.tsv lists g, n, total singleton degree A and profile for the survivors of (24), up to permutations. The log low173.log records all 19 tests, including those with no survivors. The second enumeration in inverse173.log checks all four count columns and every surviving profile by matrix inversion and a second set of tests.
- five173.tsv lists profile, observed set, inherited bound, new bound and method. Observed sets preserve their original order of serialization. The method is line, triple or disjoint for an improvement and a dash for a retained bound. The 784 choices for the fourteen profiles in minimum163.txt retain 183 bounds of one, 39 of two and 562 of four.
- witnesses173.tsv gives one certificate for each choice with bound nine. Use the basis formed by s, the first observed split, b and a, in that order. Divide every observed vector by its second entry, and write r and l for its last two entries. T consists of all records with r = z. In a triple certificate P consists of the two with l = ell and is contained in T. In a disjoint certificate P comprises the two records in the projection plane of x. Neither is in T, and both differ from x in each height. Ten choices have only the triple certificate and three have only the disjoint certificate. The row 200002121122212 with observations 1,14,24,34,45 admits both, and is counted under triple. Its alternative uses (a,b,s,x) = (25,12,13,15), z = −1, T = {24,45} and P = {1,34}.

## Notation by section

| Location | Meaning |
| --- | --- |
| (1)–(2) | The calligraphic D is the triple product gcd. A and E are total degrees. B is the product of pair factors. |
| (22), (25) | D in (22) is a denominator. U, V, H, R and T in (25) belong only to the quartic example. |
| (30)–(37) | D is the record product. A and B are missing quadratics. H and G are septics. The subscripted U defines a graph. |
| (38)–(44) | R and U multiply the primitive vector of minors. E is a coefficient gcd. The index sets T and P refer to the selected witness. |
| (46)–(58) | A and B have the meanings in (2). I and J are ideals, H is a sum of pole allowances, R is an Artin quotient, U is its square-zero ideal, and the top weight is denoted by Delta with subscript p. |

## Reproduction

Use a clean extraction and a trusted Python environment with assertions enabled. The scripts require Python 3.10 or later. The tested versions are Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6. Run either command from the extraction root.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.173_distribution.zip
~~~

Both commands check the complete manifest and compare nine scripts against results/*.log. The second command also compares the full archive with the extracted files. Keep extra files and builds outside the extraction. The calculations use an address space limit of 27,500,000,000 bytes per process on systems with RLIMIT_AS. Apply the same limit externally if this facility is absent.

| Script in code/ | Scope |
| --- | --- |
| cubic173.py | Cubic and residue identities, degree counts, complementary quadrics, parity and the quartic witness. |
| jets173.py | Moving frames, the saturated residue argument, quartic values and first derivatives, all 240 graphs and 230 signed multisets for the direct exclusions. |
| low173.py | Residual edge multisets, plane and sign tests, further necessary conditions and the resulting profile table. |
| inverse173.py | Inverse incidence matrix with determinant of absolute value 128, labelled edge counts and independently generated planes. |
| inherited173.py | Reconstructs all 5,166 entries in bound172 from bound171 in the same input file, using the covectors of (18). |
| records173.py | Exact incidences and method tests for all inherited choices, including all changed bounds. |
| coordinates173.py | Recomputes the five-record improvements by rational coordinates. Verifies all fourteen witnesses and the unique overlap of methods. |
| local173.py | The two order three examples and finite checks at orders two through six of the recurrence, Hilbert series, derivatives and integration matrices. |
| documents.py | Input digests, bilingual displays, metadata, references, numerical summaries, links and page checks. |

The starting profile list and the bound171 column are inherited. The checks cover finite computations and selected identities. The paper supplies the proofs of the general implications.

## Rebuilding the PDF

Copy paper.tex to two clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.173_EN paper.tex
~~~

For strict comparison use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching packages and fonts. From this extraction run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.173_EN.pdf ../B/GST_v3.173_EN.pdf
~~~

Every supplied build is compared with the distributed PDF by text, URI links and RGB pixels at 100 and 200 dpi on all 37 pages. The strict option also checks the original hash before provenance metadata was added. A different engine version can change the binary hash even when all page comparisons pass. Omit that option to compare content across installations. The standalone PDF and the PDF in the ZIP are identical.

| Object | SHA-256 |
| --- | --- |
| Both original builds | 73fa91e062bbdad18f535b701ee79adc99e03c7fce6d958f168548850b809e13 |
| Distributed PDF with C2PA metadata | 4d484dd4c442a31faad3f6ebd8a313abd207a752803d99aecc42d70d7b4bd6fb |
