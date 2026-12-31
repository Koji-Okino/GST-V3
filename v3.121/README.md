# Generative Structural Theory v3.121

**Final distribution** · 23 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25507522

The paper is GST_v3.121_EN.pdf. Its TeX source is paper.tex. PROOF_ja.md is the Japanese proof. Both texts contain seven numbered sections and 66 numbered displays. ZENODO.md contains the registration fields. REVIEW.md describes the changes following preparation record 136 and the scope of the checks.

## What is counted

* Projective degree 18 refers to x, p, y, q with u and v fixed. The two equations are linearly independent. No assertion of minimal degree, coprimality or sufficiency is made.
* The full gcd degree γ uses ten determinants of the five rows, with assigned homogeneous degrees. The degree δ uses eight quartics. In the latter list the same cubic occurs multiplied by each scale coordinate. Neither degree is asserted to equal the length of the actual punctured scale fiber.
* Over a direction supporting a solution the eight-row matrix has rank at least two. Every geometric fiber has length at most three. The exhibited low-rank family has I = L and fails a resultant test.
* The complex length bound is 45,992. The reflection quotient bound is 22,996. The first, second and last cubic bounds are 5,174, 15,368 and 45,992. The last includes a subtraction of 112.
* For exactly three double splits, 18 marked signed orders remain in the chosen representatives. The existence of any real realization remains open. The distinct-root lower bound remains sixteen.

## Reproduction

Extract to a fresh directory. Run the commands there in order with assertions enabled. Use Python 3.10 or later. The recorded environment uses Python 3.12.16, SymPy 1.14.0 with Python integer ground types, NumPy 2.3.5, PyMuPDF 1.26.6 and MuPDF 1.26.11. Verification is offline. No optimization solver is required.

    python3 -B code/manifest.py ../GST_v3.121_distribution.zip
    python3 -B code/replay.py
    python3 -B code/neg121.py
    python3 -B code/rebuild.py ../build121_new
    python3 -B code/pdf_check.py ../build121_new

The manifest covers all files except itself. Supplying the archive also checks the complete file list and the bytes of every member. Without the archive argument the extracted files are checked. SHA256SUMS.txt is generated last.

The 14 standard jobs require matching stdout after line-ending normalization. To compare the 16 inherited members directly with GST_v3.120_distribution.zip, pass the directory containing that ZIP as the optional argument of replay.py. Otherwise the check uses data/sources.sha256. Only those 16 members are copied unchanged. The proofs use the theorems identified in the paper. In particular, the v3.120 exclusion of simultaneous order two at zero is an input to Theorem 4. Its original checker is doubleorigin120.py in the v3.120 distribution.

The negative controls are separate. They make 30 changes to certificate or survivor data, including six tests of the additional verifier, and alter three logs in a temporary copy. Each alteration must fail at the intended assertion. Six checks run on the original and restored inputs. File snapshots protect the source directories. Do not write into code, data or results during this test. Its transcript is results/neg121.log.

Use a new build directory each time. The recorded environment uses pdfTeX 1.40.26 (TeX Live 2025/dev/Debian) with the packages in paper.tex. The builder disables shell escape, fixes the date and runs two passes independently in A and B. The clean builds must be byte-identical. The strict PDF check also compares against the recorded TeX hash. The distributed PDF has its own hash because its internal representation changed in storage. Page text and every RGB pixel at 100 dpi are compared against the two clean builds. An alternative TeX installation may be tested with

    python3 -B code/pdf_check.py --visual ../build121_new

This still checks the two new builds against one another and all 27 pages against the distributed text and pixels. It explicitly reports a different archived TeX hash where applicable. The PDFs can differ bytewise even if the pages agree. Exact rendering requires the recorded renderer and fonts.

Keep total computation memory within 27,500,000,000 bytes. Run the checks sequentially. On systems with RLIMIT_AS, limit.py applies a per-process ceiling in addition to any lower inherited limit. The per-process limit alone does not enforce aggregate memory use. Do not use Python -O or -OO. The maintenance flags --record and --write are unnecessary for verification.

## Direction calculations

* matrix120.py reconstructs the five original rows by monic remainders and checks their weights, reflection and the two quartics. It uses directions120.py and scale119.py. The old scale.tsv is included for comparison.
* scale121.py implements (9) in order R,S,D,E,C with the shift increasing inside each block. Index zero is the constant triple. A row of shift k has weight w minus k. The two column identities and the divisibility tests are in the full integer polynomial ring. The indicated minors are then evaluated at the rational points of (13). For each point the two raw determinants, two reduced determinants and three signed reduced cofactors are given modulo 101.
* family121.py reconstructs the special rows directly. In (28) the selected rows have one-based indices 1,5,6. ranksample121.py checks the rank formulas on 16 rational examples by direct polynomial gcds, including the minimum order at infinity. The formulas for general directions are proved in the paper.
* rank121.py uses X = x, Y = y/q and p = 1. The internal symbols are printed in lower case. The transformed D includes division by q. The checker verifies the reflected rows modulo the endpoint equation and checks the fifth power and the specialization of N in the quadratic branch of (40). Positions in a row start at zero in Python. For example H[2] is the third component. The small special-case calculations use rational Gröbner bases. The three resultants in (38) are each computed by a quadratic remainder recurrence and compared with an independently expanded Sylvester determinant of size six. After exact division by the displayed units, content means integer content in both u and X.
* For each final X-resultant in u the bound d is the sum of the two cross-products of the bidegrees. Consecutive values from 2 to d + 2 are used for Newton interpolation. Both X-leading coefficients are tested at every value. A further evaluation at d + 4 checks the reconstructed integer polynomial. The final gcd is divided exactly by all the stated powers. Ideal reductions are over the rationals. This job takes longer than the other standard checks.

## Boundary

boundary121.py imports the chart from boundary113.py, plane115.py and degree112.py. These inherited modules supply the rows. Variable names I0, L0 and l in the full determinant log mean X, Y and ℓ. The parameters have the order in (42). The program differentiates before restriction, keeping all three parameters free. It checks exact division by the factors of (46), primitivity in X over the rational polynomial ring, the three integer contents and the two discriminants. The restricted line is used for the simple-root and unit checks. The entire residual divisor restricts to the retained polynomial up to a scalar. The local regular-sequence and cycle arguments are in Section 5. count121.py checks the arithmetic and primitive direction counts.

## Marked orders and certificates

four120.py repeats the preceding four-double check using data/twoaxis.json. three121.py verifies the new integer certificates. direct121.py separately enumerates insertions with all eight sign choices at once. It checks the 178-word partition and survivors, leaving the integer identities to the two certificate verifiers.

### Separate reconstruction of Theorem 7

Run python3 -B code/crosscheck121.py for a second reconstruction. It imports no mathematical code from the other checkers. It reads the same representatives and certificate files, uses their indexing conventions and tests each of the 1,095,600 completed words separately. It sorts the primitive contrasts by residual degree only for the initial discrepancy test. For linear certificates the order is lexicographic. The check uses original slots as labels, so that two occurrences of the same simple letter stay distinct. It expands products of affine forms by monomial and tests every coefficient over the integers. For a discrete sign or interval assignment it counts the matching masks and requires exactly one. This test does not depend on finding new multipliers.

### Inherited conventions

Use Python 3.10 or later with assertions enabled. Run python3 -B code/four120.py to check all signed words and certificates. All acceptance tests use integers. During discovery a linear programming solver suggested supports. Rational reconstruction or solving on the selected supports over the rationals, followed by clearing denominators, gave the stored vectors. The solver is unnecessary for verification.

The signed words use the full split degrees. The 49 records in data/cert.json come from v3.119. The 162 additional records in data/oneaxis.json have the same format [signed subword, retained double letters, pole Q, coefficient list]. Cut immediately after Q. Omit Q, keep the suffix, append the case-reversed prefix, and read from left to right. Put the original signed Q at the left end and its opposite at the right. Process the primitive five-tuples in increasing lexicographic order. Retain rows visible at Q whose forced interval count equals the residual degree. The coefficients multiply the following expressions in the indicated order.

1. Consecutive differences of finite marks, earlier minus later.
2. All interval inequalities in primitive-row order, sorting the intervals of a row from left to right on the line just described. Give l − u first and then u − r for a root u in (l,r), omitting infinite bounds.
3. The common-sum equations in the same primitive-row order, including degree-zero rows.

The 13 data/twoaxis.json records consist of [representative number, signed word, double letters, Q, R, sparse weights]. Set X(Q) = infinity and X(R) = 0 in the positive direction of the word. The second chart is Y = −1/X. In each chart the coordinate vector uses finite common marks in original word order, including each double mark once, then the sums for absent quadratics in FHIJLNO order, then the common sum of nine roots. A repeated simple letter contributes two separate finite marks. For the first common mark let C = X₀Y₀ = −1. Flatten an outer product in row-major order, first chart index outermost.

In each chart the fixed mark-order and finite residual bounds form a lexicographically sorted set of distinct coefficient tuples, all written as negative expressions. The degree-zero equations form another such sorted set, using common sum minus invisible sum. For rows visible at both poles, sort the distinct records (residual degree, residual-sum coefficient tuple, product sign, forced gap count) lexicographically. Only degrees one and two are recorded. The sign is (−1) raised to the number of forced gaps on the arc Q to R.

Each sparse entry [i,c] uses a zero-based index in the concatenation of the following three groups and a nonzero integer multiplier. Order within the groups follows the code.

1. Strictly positive rows. Take all products of negative expressions from opposite charts, first chart outermost. Then for each absent factor append UV − 4C for its two sums U,V.
2. Nonnegative rows. For each absent factor append −UV, then for each degree-two record append minus the product sign times the two residual sums multiplied together.
3. Equalities. Multiply each first-chart degree-zero equation by every second-chart coordinate. Then multiply each second-chart equation by every first-chart coordinate. Append XᵢYᵢ − C in word order for the common marks after the first, then Z_X Z_Y − C for the degree-one records.

The checker requires nonnegative multipliers for both inequality groups, a positive multiplier for some strict row, and zero total coefficient on every product coordinate.

### Three-double records

The program code/three121.py uses the unchanged v3.120 code/four120.py, code/double119.py and code/limit.py, together with data/cert.json, data/oneaxis.json, data/orbits.tsv and data/survivors.txt. It uses only Python integer arithmetic and the standard library. Run python3 -B code/three121.py. During discovery a numerical LP solver suggested supports. Fraction-free elimination over the integers, back substitution over the rationals and denominator clearing gave the sparse integer rows. Solver outcomes, including several inconclusive floating-point statuses, are not used for any exclusion. For each accepted record the supplied verifier requires exact cancellation, nonnegative multipliers on all inequality rows and a positive multiplier on at least one strict row.

* three_linear.json has the one-axis format of data/oneaxis.json. The entries of three_pairs.json have the two-axis format of v3.120. In both cases use the ordering in the v3.120 archive.
* three_joint.json has records [row, word, doubles, sparse weights]. Within each of the strict, weak and equality groups, concatenate tests j = 0, 1, 2 in that order. The order within a test is that of v3.120. All sparse indices start at zero.
* three_signs.json records [row, word, doubles, Q, R, leaves]. Each leaf gives a mask and sparse weights. The mask runs through the absent factors in FHIJLNO order. A sign of zero omits a constraint. Entries +1 and −1 select s as above.
* three_sectors.json records [row, word, doubles, leaves]. Each leaf gives [Q, R, mask, sparse weights]. The pair Q, R must be adjacent in cyclic pole order. Codes 0, 1, 2 specify the global index of the nonpositive coordinate in the four-case cover. Code 3 specifies all sums in [0,2] and −1 omits a constraint.
* In the last two groups extend the v3.120 strict list by the new discriminant inequalities, in sorted residual-record order. The extra weak linear rows in each chart follow hidden-factor order, lower bound before upper bound when both occur, using nonpositive expressions. Append weak products in three blocks, new by old, old by new and new by new, with first-chart index outermost and old denoting the sorted strict linear forms. The equality group is unchanged. The program uses the same three-group indexing throughout.
* three_left.json contains the remaining [row, word, doubles] records. The checker verifies exact set agreement, excluding duplicates. The log includes counts for all 14 representatives.
