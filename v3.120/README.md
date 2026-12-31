# Generative Structural Theory v3.120

**Final distribution** · 23 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25507327

The English paper is GST_v3.120_EN.pdf. The source is paper.tex. PROOF_ja.md contains the Japanese proof with the same seven sections and 55 numbered displays. ZENODO.md gives the registration fields. REVIEW.md explains the changes following preparation record 135 and the scope of verification.

## What the results count

* The scale fiber fixes u, v and the projective endpoint tuple. It has length at most four. There are 90 complex directions, including 24 real directions, with simultaneous vanishing of the constant and linear terms. All fail to give solutions.
* The bound for the normalized complex scheme is 46,262. Its reflection quotient has length at most 23,131. The three successive bounds after the quadratic sections are 5,204, 15,458 and 46,262. The final section includes a further subtraction of 112.
* At a real solution at least sixteen distinct points occur among the nineteen split roots on the complex projective line. Existence is open.

## Reproduction

Extract the ZIP to a new directory and run the commands below from that directory. Use Python 3.10 or later with assertions enabled and the -B flag. The recorded environment uses Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5, PyMuPDF 1.26.6 and MuPDF 1.26.11. The checks need no network access. The PDF hashes depend on the fonts and rendering software.

    python3 -B code/manifest.py ../GST_v3.120_distribution.zip
    python3 -B code/replay.py
    python3 -B code/controls120.py
    python3 -B code/rebuild.py ../build120_new
    python3 -B code/pdf_check.py ../build120_new

The first command checks each file and the entire ZIP list. Omit the ZIP argument to check the extracted directory alone. To compare ten inherited members byte for byte with the previous archive, pass the directory containing GST_v3.119_distribution.zip as the optional argument to replay.py. Without that argument the ten files are compared against data/sources.sha256.

The replay executes thirteen jobs in sequence and requires full stdout agreement with their individual logs. The 27 negative controls alter temporary copies, require rejection and restore each file. Two controls target the identity of the rejected lift and the exclusion of the first entry in each triple in (25). After restoration the suite reruns all thirteen jobs. Two additional standalone checks for the previous five-double case and the worked example on page 20 have logs double119.log and example120.log.

    python3 -B code/double119.py
    python3 -B code/example120.py

Use a fresh directory for each pair of builds. The recorded TeX environment uses pdfTeX 1.40.26 (TeX Live 2025/dev/Debian), with the packages declared in paper.tex. Two passes run in each directory with shell escape disabled. The two fresh outputs must be byte-identical. Strict comparison also requires the recorded TeX hash. The distribution PDF has a separate hash. On another TeX installation the following command allows a difference from the recorded TeX hash if the page text and 100 dpi RGB pixels still agree everywhere.

    python3 -B code/pdf_check.py --visual ../build120_new

Keep total computation memory within 27,500,000,000 bytes. Run commands sequentially. The per-process address-space limit on systems with RLIMIT_AS is an additional safeguard. It does not enforce the aggregate limit. Do not run Python with -O or -OO. Use the recorded package versions for exact output comparisons. The optional maintenance flags --record and --write are unnecessary for verification.

## Scale equations

* matrix120.py constructs the five rows using exact monic division. It checks the row weights, starred rows modulo (4), and the first two determinants against the six-variable expression Z/x. Coefficient rows are in ascending scale degree. The witness (14) is evaluated with rational endpoints (122/5, 537/10, -92/5, -123/10) in x,p,y,q order, u = 3 and v = 1.
* scale119.py regenerates every term of data/scale.tsv and reproduces the primitive normalization used in the previous version. The witness for the previous two-quartic resultant is 58 modulo 101. The new minor in (14) uses the unnormalized expression and gives 89.
* directions120.py uses (18) to (24) and a separate common-value-zero branch. It computes reduced lexicographic bases over Q. The expression raw uses the variable order u,v,x,y,p,q. All computations divide only by explicitly controlled factors.
* doubleorigin120.py repeats the low-coefficient test with just the first two coefficients of each quartic. It splits the eliminants, verifies the lifts over exact number fields and counts distinct real roots. Cases CD and DC are counted separately by reflection. The exceptional direction with scale reversal is counted once.

### Reading table (25)

The degree column records multiplicities in the eliminant. Each triple counts distinct lifts after factoring over the indicated fields. Its first entry records a failed unit test. Only the other two entries contribute directions. In DD the first entry is one in both columns, for the same real lift (u,v) = (0,1). Here u = p = 0. The detailed check and each subtotal are printed in results/doubleorigin120.log.

| Case | Complex directions | Real directions |
| --- | ---: | ---: |
| BB | 16 | 2 |
| CC with nonzero common value | 8 | 6 |
| CD | 19 | 3 |
| DC | 19 | 3 |
| DD | 27 | 9 |
| CC with zero common value, (23) | 1 | 1 |
| Total | 90 | 24 |

There are 53 reflection orbits over the complex numbers and 16 orbits of real directions. The directions in this table all fail to support a solution of (3).

## Boundary calculations

* rows120.py rebuilds the nineteen rows in (28) by coefficient extraction from the affine formulas and checks the derivatives in (32). The inherited degree112.py, boundary113.py and plane115.py supply the comparison rows.
* curves120.py differentiates in the original ten coordinates of (29). The later parameter change in (36) changes the coordinates used to express the restricted functions. It leaves the transverse columns unchanged. The free variable is always f. The three omitted rows have one-based indices 8, 10 and 9.
* points120.py starts from the unrestricted jets of curves120.py and uses (39) and (40) without any auxiliary hyperplane. The logs give every retained polynomial by its primitive positive-leading coefficients in descending order. Degrees are used as lower bounds.
* count120.py checks (42), (44), (47) and (48). The values 46,374 and 23,187 printed by curves120.py are intermediate bounds. The last cubic removes a further 112, giving the final bounds of 46,262 and 23,131 in points120.py.

## Signed orders and root sums

four120.py checks the enumeration and integer identities. reciprocal120.py evaluates the bilinear identities on every pair of coordinate basis vectors with a separate construction of the row signs. For the latter computation pass no argument to use the accompanying data. The consecutive counts are 1,772, 755, 13 and 0. The count of 1,772 signed words is unrelated to the degree bound of 1,772 in (42).

### Double-root certificates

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
