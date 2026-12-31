# Generative Structural Theory v3.183 — Monic Recurrences at Semigroup Gaps and Recovery of Five Binary Forms

Final distribution • Preprint • 2026-12-30  
Koji Okino • SD Lab LLC • ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25741498

## Results and scope

1. Pages 2–8. For positive semigroup gaps in the setting of (1), a common monic recurrence exists exactly when gcd(e,m) divides the gap. Theorem 1 classifies minimum degrees through three. For e = 4 and gcd(e,m) > 1, q = m - 4 is the only gap with minimum degree three. The least finite degrees above three and the converse for dependence of the fourth coefficient alone at coprime exponents e >= 5 are open in general.
2. Pages 9–17. In the nonic setup of Section 2, Theorem 2 lowers the upper bound from seven to six for IDs 1, 9 and 32. Proposition 1 constrains thirteen more choices by a fixed plane of cubics and two projectivities. It leaves their bound at seven.
3. Pages 18–25. At gap six and residual degree six in degree fifteen, Theorem 3 reduces twelve real candidates to four. The reciprocal identity (46) holds under the hypotheses on pages 19–20. The enumeration uses the geometric rules of this paper and its references. No realization of a remaining profile is asserted.

All 55 numbered displays and the unnumbered list in Theorem 3 are identical in the English source and PROOF_ja.md. The three theorems, Proposition 1, the profile list and all five classification tables are unchanged from the first draft. This release clarifies the annihilator tests and the small exponents in Section 1, the multiplicities in Section 2 and the coverage of the traversal search in Section 3. It adds exact computations of 130 minima and a separate check of local transitions. No independent peer review is implied.

## Replay

Start with a clean extraction. Keep any new output and the ZIP itself outside that directory. Use a trusted Python installation with assertions enabled. The reference environment has Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0 and PyMuPDF 1.26.6. All numerical checks use exact arithmetic. Code loads limit.py by absolute path. On systems with RLIMIT_AS this imposes a 27500000000 byte per-process ceiling or a lower existing limit. On other platforms use an equivalent external limit.

~~~sh
python -B code/replay.py --full
python -B code/replay.py --full --archive ../GST_v3.183_distribution.zip
~~~

The first command verifies all digests and compares twelve outputs with their distributed logs. The second also checks filenames and contents against the archive. To run the checks separately, use

~~~sh
python -B code/fourth183.py
python -B code/ranks183.py
python -B code/pairing183.py
python -B code/records183.py
python -B code/lift183.py
python -B code/residues183.py
python -B code/steps183.py
python -B code/real183.py
python -B code/orders183.py
python -B code/compare183.py
python -B code/census183.py
python -B code/documents.py
~~~

| Program in code/ | Verification |
| --- | --- |
| fourth183.py | Symbolic identities in (9)–(17), then direct multinomial expansion with rational elimination on 14 finite systems |
| ranks183.py | A second series computation by differentiation and rational row reduction, then a sweep of all 265 eligible triples in the box on page 25 |
| pairing183.py | Top-weight functional and exact rational elimination over all indices for 130 coprime triples |
| records183.py | All choices generated from the 196 inherited profiles, indicator determinants, two pairs in (24), three updated tables |
| lift183.py | Coordinates from a five by five basis including the constant vector, both span tests for (40), polynomial cancellations and determinant signs |
| residues183.py | Local terms and lower bound in (46), and algebra of signs and values in (51)–(53) |
| steps183.py | Reconstruct the order and signs for 84,480 inputs to the forward transition function |
| real183.py | Forward traversal from a fixed simple pole, exact residue and sign comparisons |
| orders183.py | Separate allocation and backward search with ten comparison bits, full label residues and comparisons between consecutive samples |
| compare183.py | Direct comparison of allocations, real multisets, marked orders, signs and the decision on every traversal |
| census183.py | Input digests, residual graphs, table update, and the inherited subset of 784 choices |
| documents.py | Document fields, displayed equations, table and log checks, page ranges, PDF text and links, and optional comparisons with fresh builds |

## Interpretation

In (2) the same coefficients work for every index starting at k + 1. Checking the first relation alone does not justify the use of the annihilator ideal on page 4. For example the fourth coefficient at (4,9,11) is dependent but no common monic recurrence of degree three exists. The finite tests in fourth183.log give e, m, q and the least successful degree through three when only indices through nine are imposed. The second program also tests all eligible triples with 4 <= e <= 8, e < m <= 12 and 1 <= q <= 14, using indices through eight. The two sample sets overlap. The proof of Theorem 1 uses the formal argument and exact identities.

The file results/pairing183.log gives e, m, q, r, a, b, k for every positive gap of (4,5), (4,7), (4,9), (4,11), (5,6), (5,7), (5,8), (5,9), (6,7) and (7,8). In this log a and b are nonnegative with r = ae + bm. The representation is unique because r < em and e and m are coprime. The computation first determines k, then compares it with (a+1)(b+1). There are 130 matches, including 25 of degree four for r in {3e, 3m, e+m}. This is a finite observation. A general formula for k remains open.

For each pair, the program forms the rows of the homogeneous ideal at weight t = f+1 from the generators and all monomial multiples of the required weight. Its one-dimensional annihilator supplies the functional on that weight. For a proposed degree k, use one unknown per monomial in each coefficient of weight j, for j from 2 through k. For every i from k+1 through t-q, multiply (2) by each monomial of weight t-q-i and apply the functional. By the perfect pairing in Section 1 this tests equality in the quotient, and weights above t vanish. A pivot in the last column contradicts monicity. The first feasible degree is the minimum, starting with degree zero.

For (24) and (40), column coordinates use the observed order with the central label removed. In (24) we permute the four outside labels and take differences from the second value. In (40) the fourth value is zero. The labels b,a in the final two basis positions are the second and first centers of the inherited row.

The two real enumerations implement the same local rules independently. The order and sign choices before applying (46) include an overcount. Any actual configuration must occur among them. The tables do not count geometric solutions. A multiple zero may be represented by consecutive copies. The rising-zero test requires an isolated copy with no regular singleton. All comparisons use rational arithmetic.

In steps183.py the 176 labelled event cases are tested in each of 120 orders with four pairs of signs. The ten orders of vanishing determine the outgoing comparisons and hence the new ranks. The test checks the step function of real183.py, including the 8,400 accepted transitions and 76,080 rejected inputs. Extra restrictions imposed by the caller, such as the missing-label condition at a triple, are separate. Geometric coverage relies on the local classification and the passage from an actual configuration to a traversal on pages 21–24.

## Data and dependencies

The five inputs and code/limit.py are byte copies from GST_v3.182_distribution.zip, SHA-256 c5499a39780e54ae666781ed39f373ab452217ff288ee961096426fc71fbdded. The TSV files come from results/ and minimum163.txt from data/. The order of edges is 12,13,14,15,23,24,25,34,35,45. The status outside means A < 5. The other status retained indicates a surviving candidate with A >= 5. To regenerate tables use --write with records183.py or census183.py in a disposable copy.

| Table in results/ | Rows | Contents |
| --- | ---: | --- |
| five183.tsv | 5166 | Choices, old and new upper bounds and stable IDs where applicable |
| improvements183.tsv | 3 | Changed rows, directions and height differences |
| seven183.tsv | 29 | 26 choices at seven and three at eight |
| gap183.tsv | 445 | 191 and 254 candidates in degrees twelve and fifteen |
| boundary183.tsv | 58 | Minimum levels, with 54 and four candidates respectively |

The cited archives were checked separately using their own replay programs and the archive option. For each archive the following table records the SHA-256 of the ZIP, the number of manifest entries and the number of checks. The inherited results are used as cited. These replays do not reprove all dependencies.

| Version | SHA-256 | Entries | Checks |
| --- | --- | ---: | ---: |
| v3.182 | c5499a39780e54ae666781ed39f373ab452217ff288ee961096426fc71fbdded | 38 | 10 |
| v3.180 | f5a843bcda314574afec42339405d612251e2e080d0ef52cfddf2a06e3a30835 | 45 | 14 |
| v3.179 | 02e77a598a82c6ad632d0b641aa94790b75399cb0eec3981cf8e6a70c24b10a6 | 40 | 11 |
| v3.176 | 01eaf6b6228d0612cada5fffb3bb32435bbc1b824465a07ed10ad533a85f51a9 | 35 | 9 |
| v3.181 | ad21064f8130b6b004fe2942d15b03f5761915f847c248b36b9c0ea020cd967b | 39 | 11 |
| v3.178 | bd3cdee0e3931e0e7cb98b9d24b4f4274f922374e6619c5ec2f06eafc221af58 | 37 | 11 |
| v3.177 | 88ad9bba3dc316353a9dec8982a047b7c0d32e513c929d9ffc2b9ef6883dce85 | 37 | 10 |
| v3.175 | fbd93c4fe211805fedc5c9b7a2de2bfbaa1ad7d7aff13c121e2c4c4f3c5ca105 | 34 | 9 |
| v3.174 | 26f2bc56950037fb62232a37021bda57a7fe9677372fb007c817a36965f9068a | 36 | 10 |

Total 341 digests and 95 successful checks across nine versions.

## PDF build

Copy paper.tex into clean directories A and B outside this tree. Export SOURCE_DATE_EPOCH=1798588800, FORCE_SOURCE_DATE=1 and TZ=UTC. In each directory run twice

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.183_EN paper.tex
~~~

Run either comparison below from the ZIP extraction. Both check all pages for identical extracted text, URI targets, link locations and RGB pixels at 100 and 200 dpi. The second also checks the original build hash. For binary reproducibility use pdfTeX 1.40.26 with matching packages and fonts. Other environments, including pdfTeX 1.40.25, can produce a different hash even if page contents match. The content comparison is available without --strict.

~~~sh
python -B code/documents.py ../A/GST_v3.183_EN.pdf
python -B code/documents.py --strict ../A/GST_v3.183_EN.pdf ../B/GST_v3.183_EN.pdf
~~~

The standalone PDF and the one included here have identical bytes. The stored PDF carries C2PA provenance metadata.

| PDF | SHA-256 |
| --- | --- |
| Original two-pass build | b43918de3ad0790293f86fc091f3c90fcb26d2ae1c38e1b40e40845587cb8e73 |
| Stored copy | 7cf0e0898cb7c1fe26c2d0929284c71a391ef7cb4e9bc54faecd7596b939a87d |
