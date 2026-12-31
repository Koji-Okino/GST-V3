# Generative Structural Theory v3.174 — A Necessary Collision at Gap Six and Recovery of Five Binary Nonics from Five Quadratic Records

Preprint • Koji Okino • SD Lab LLC • 29 December 2026  
DOI 10.5281/zenodo.25707388

GST_v3.174_EN.pdf contains four sections, four theorems and 44 numbered displays in 26 pages. The source is paper.tex. PROOF_ja.md contains the Japanese proof. ZENODO.md gives the deposit fields and the two direct references.

## Results and limits

- Section 1, pp. 2–9. In characteristic zero at gap six, n at least nine and total singleton degree A at least five, the ratio in (6) has positive degree D. Its fiber at 33/10 consists of D simple points of pair order two and triple order one. These are geometric points, possibly nonreal. For real forms the result applies for n at least 21. With E = 2 and n = 12 there must be two such points on the same split.
- Section 2, pp. 10–13. The quartic tests leave 13 profiles at gap four and 40 at gap five. At gap six the quartic and collision tests together leave 237 in degree 12 and 366 in degree 15. These are necessary conditions. The only remaining profile in degree 12 with E = 2 is 012224333112011. No existence claim follows.
- Section 3, pp. 14–19. At n = 9 and d = 18, 18 of 5,166 bounds improve, with 14 moving from nine to eight, three from seven to four and one from seven to six. All 784 choices for the fourteen profiles at total real multiplicity two keep their previous bounds. The maximum upper bound of eight occurs in 120 choices. Attainment is open.
- Section 4, pp. 20–25. Under the marked incidence hypotheses, I and J have equal integral closures. The reduction of the completed ring is a power series ring. Equality I = J follows when J is a complete intersection. The length bound for blocks with normalization index one drops the span hypothesis. For orders 6, 8 and 9, the parameter ideal comparison allows a factor of 165. With pure monomials the choice q = 17 in the corollary gives 4389, and the local quotient by the full block ideal has length 73. The example makes no assertion about a global map.
- Page 26 gives remaining questions and references. In particular gap six in large real degrees, the minimum real multiplicity for nonic equality and unrestricted equality I = J remain open.

## Notation and data

In Sections 1 and 2, A and b are the singleton and pair degrees. E is the total residual degree. Section 1 uses I for a differential invariant, D for a count and a for a function. In Section 3, A and B are missing quadratics, D is the product of records and I indexes records in a plane. Section 4 returns to the same degree conventions as Section 1 and uses I and J for ideals. All profiles list split degrees in order 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Keep leading zeros.

The three inputs in data/ are byte copies from GST_v3.173_distribution.zip, SHA-256 7d0a5df0776ba6768057fbb280a138f9639a880e3248e910618a0caf7afaf9da. They are results/five173.tsv, results/low173.tsv and data/minimum163.txt in that archive. The checks rely on the cited results and the inherited five-record list.

The six output tables in results/ are tab separated with one header row each.

| Table | Reading the columns |
| --- | --- |
| profiles174.tsv | The 975 rows of (26) before the new filters. The first failed quartic test and a witnessing pair are given, or pass and a dash. The 615 passing gap six rows continue into the next table. |
| collisions174.tsv | The 615 gap six rows in (28). Outside means A below five. Pass means a covering has been found. Fail excludes a profile. A witness lists parts separated by spaces. D, X and Y have the meanings of (27), T represents either V or T, L means equal orders and M unequal orders at type 221. Each part lists its residual edges with repetitions. |
| five174.tsv | Profile, observed record labels, previous bound, current bound and method for each choice. A dash retains the previous bound. An upper bound does not assert there exists a completion. |
| witnesses174.tsv | One certificate per improvement. A line row lists three collinear splits in s. When x is present, I gives its two records. In rows other than line, s gives the first test split, J the three records of one direction in (36), t the split used for the second test (possibly s again) and T its equal first heights. For each single test split use it, the first observed split, b and a as the ordered frame. A dash denotes an unused field. |
| small174.tsv | All 32 surviving gap six profiles with E = 2 or 4, including residual edges with repetitions and one covering each. The counts for E = 2, 4 are 1, 15 in degree 12 and 3, 13 in degree 15. |
| eight174.tsv | All 120 choices with bound eight. The previous bound and method identify 106 inherited choices and 14 improvements. See the incidence columns below. |

### Reading the incidence columns

Use the line L through the two missing splits a and b as in (30). For each x off L with positive residual weight j_x, count the records in its plane through L. The column one_record_splits lists those x for which the count is one. The field plane_case divides the rows as follows.

| Value | Choices | Test |
| --- | ---: | --- |
| none | 14 | The list is empty. |
| single | 26 | The list is nonempty and no two listed splits lie in the same plane through L. |
| shared | 49 | Some two listed splits lie in the same plane through L and the line joining them contains a or b. |
| distinct | 31 | Some two listed splits lie in the same plane through L, but no such line contains a or b. |

The column example_pair gives one qualifying pair for the last two cases. The column eligible_triple gives one collinear triple of eligible splits in a common plane through L with finite nonzero height slope as in (33), if present. A dash indicates absence. Five choices have such a triple, including three among the 106 with a nonempty list. Thus 115 choices lack this triple. When N = 8 and e = 4, the degree bound on the determinant in the proof of (33) is eight, so vanishing on eight roots alone does not settle that case. These two index tables preserve the bounds and conclusions of the four main tables.

## Reproduction

Run from a clean extraction with assertions enabled. Use Python 3.10 or later in a trusted environment. Tested with Python 3.12.16, SymPy 1.14.0 and PyMuPDF 1.26.6.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.174_distribution.zip
~~~

The first command checks every manifest entry and compares ten scripts against results/*.log. The second also compares the entire ZIP with the extraction. Keep additional files and builds outside the extraction. The address space limit per process is 27,500,000,000 bytes on systems with RLIMIT_AS. Apply the limit externally on systems without this facility.

| Script in code/ | Scope |
| --- | --- |
| gap174.py | Cubic equation, leading terms, residues, exceptional constants, algebraic elimination and selected Laurent coefficients for (21). |
| profiles174.py | Degree enumeration, 45 planes, signs, three inherited tests, quartic filters and the full first table. |
| positive174.py | Hessian, singleton expansions, indicator values, all first failed quartic tests and witnessing pairs. |
| collisions174.py | Residual edge coverings by recursion and the second table. |
| cover174.py | Independent verification of the 199 coverings and exclusion by multiset enumeration for the 12 failed profiles. |
| records174.py | Incidence search by rational coordinates and both record tables. |
| witness174.py | Verification of all 18 certificates by determinants in a different basis. |
| local174.py | Standard monomial counts for 165 and 73, and the separate formula L(6,17) = 4389. |
| index174.py | The two index tables, computed from (2), (30) and ranks of indicator vectors. |
| documents.py | Input hashes, tables, bilingual displays, metadata, references and complete PDF comparison when builds are supplied. |

The logs in results/ have the same stems as their scripts. These checks cover finite steps and selected identities. For (21), the script checks the cancellations for a balanced pair, the coefficient of order minus two in I and the leading ratios. Page 9 derives the fiber bounds with multiplicity. Pages 15–19 prove the polynomial and resultant arguments. Pages 21–25 prove the arc, radical and length statements. Those arguments require mathematical review in addition to running the scripts.

### Changes in this release

The four main tables, inherited inputs, all 44 numbered displays and the deposit fields are unchanged. Page 5 singles out the nonconstancy lemma. Page 9 expands the multiplicity argument and covers degree six. Page 10 evaluates H after cancellation at a mark. Pages 14–19 explain distinct completions, the boundary of the determinant estimate, reuse of a split and the field degree. Pages 21–22 specify the arcs and the formal substitutions. Page 25 distinguishes the two bounds from the exact local length. Page 26 specifies the permutation action on profiles. Each PDF hash below belongs to this release.

## Rebuilding the PDF

Copy paper.tex to two clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798502400, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.174_EN paper.tex
~~~

For strict comparison use pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with matching packages and fonts. From this extraction run

~~~sh
python -B code/documents.py --strict ../A/GST_v3.174_EN.pdf ../B/GST_v3.174_EN.pdf
~~~

Every supplied build is compared with the distributed PDF by text, URI links and RGB pixels at 100 and 200 dpi on all 26 pages. The strict option also checks the original hash before provenance metadata was added. A different engine version can change the binary hash even when all page comparisons pass. Omit that option to compare content across installations. The standalone PDF and the PDF in the ZIP are identical.

| Object | SHA-256 |
| --- | --- |
| Both original builds | dcae1d6d6a738f452a60b7f1fa0d1ea9b0b675f3253fbf6bed4a1df4294cb380 |
| Distributed PDF with C2PA metadata | f3f2b6f47c0318d664a882c9ef264ce566de319755eb4750e9073ba8d9cff4de |
