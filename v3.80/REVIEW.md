# GST v3.80 — Preprint

DOI 10.5281/zenodo.25326634 · 18 December 2026

## Review record 94 · Addendum 01 checklist

The mathematical statements, the 32 numbered displays, all decision and reconstruction routines and the deposit fields are unchanged from research draft 01. The page header now reads PREPRINT. Body text changed on pages 1–4, 7 and 10–12. The Japanese proof follows the same changes. The two additional displays have no equation numbers.

### The plane equation and the single remainder · pages 1–4

The first identity in (4) is the plane equation. The Plücker identities in (3) concern the minors. The text distinguishes the two and writes out the ten Vandermonde products in indexed form. In Step 4, the cases c = 1 and c = 2 now appear separately.

The example after Lemma 2 gives weights zero to 12 and 34. In the proof of Theorem 1, cancellation of C leaves W/C coprime to Qᵢⱼ/C. The sign in (8) follows from Qᵢₗ xₖ = Qᵢₖ xₗ + Qₖₗ xᵢ. At a root of C, a unit minor across the two classes propagates divisibility by the full local power.

### One crossing test · page 7

In the proof of Theorem 6, the three edges disjoint from the pivot are the three sides of the complementary triangle. After applying Lemma 4, a nonzero solution has nonzero ρ by the support argument of Section 3. Normalize ρ to one before comparing the squares.

### Determinants and one evaluation · pages 10–12

In Theorem 7 the order at each root on the complementary triangle follows from (5). For the converse after (28), use row i. In Step 3 of Theorem 8 use row 1. For either row r the prescribed data give

\[
 w_r(z_a w_b-z_b w_a)=Q_{rb}w_a-Q_{ra}w_b=Q_{ab}w_r.
\]

The last equality is the plane equation (4). Cancellation takes place in the polynomial ring, including when the row entry vanishes at a particular point.

In the zero-scalar case of Theorem 7, (27) gives the nonzero multiplier \(-L'(UV/D')\) in the one-point test. In Theorem 8, (31) determines H. Squarefreeness of D gives all five quartics by exact division. With the stated polar value, the numerator after cancellation of D is the square of the determinant, so the scalar equals one.

### Compare the files

The input ZIP has SHA-256 `67426626db9d20a45c5075dba926f10ced91b238fc3dc9f7b7e96158abbca5fe`. Its PDF has SHA-256 `c6da6d7b3225050719cbbd155db222945f7daeaefccd3ef12257ab93b383fc4b`. The standalone input agreed with the archived input PDF.

Of the twelve Python files only `rebuild.py` and `doc80.py` changed. The former uses the preprint filename. The latter checks the preprint header on each page. All six recorded standard outputs agree with the draft. The TeX logs, PDF comparison record, extraction log and manifest refer to the preprint. The publication date and DOI are the supplied deposit fields. The link check compares destinations in the document and does not establish DOI registration.

### Supplementary checks

Run each block separately in Python without optimization. The first uses SymPy and checks the signs by polynomial expansion.

```python
import resource
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
limit = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))

from sympy import symbols, expand
U,V,zr,za,zb,wr,H,L = symbols("U V zr za zb wr H L")
Qra, Qrb = zr*U-za*wr, zr*V-zb*wr
Q = za*V-zb*U
# The same calculation holds for r=i and r=1.
assert expand(Qrb*U-Qra*V-wr*Q) == 0
# In (27), multiply M by D' before comparing.
assert expand((-L*U*za)*V**2-(-L*V*zb)*U**2 + L*U*V*Q) == 0
# In (23), cancel D in the numerator before dividing by Q^2.
P = (za**2-H*U**2)*V**2-2*(za*zb-H*U*V)*U*V+(zb**2-H*V**2)*U**2
assert expand(P-Q**2) == 0
print("Determinant, zero-scalar evaluation and polar numerator verified.")
```

The second enumerates all nonnegative integer weights of total at most eight by placing ten bars among eighteen positions. It computes the scores by (6), independently of the block enumeration in `check_adaptive80.py`.

| Weights | Minimum 0 | Minimum 1 | Minimum 2 | Total |
|---|---:|---:|---:|---:|
| Each at most five | 19,961 | 19,567 | 3,570 | 43,098 |
| At least one above five | 630 | 30 | 0 | 660 |

Only the first row fits the individual excess bounds of sextics. Neither row asserts that a given vector is realized by a global input.

```python
from collections import Counter
from itertools import combinations
from math import comb
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
limit = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (limit, hard))

edges = list(combinations(range(5), 2))
counts = [Counter(), Counter()]
# Ten weights and a slack variable sum to eight. Encode them with ten bars.
for bars in combinations(range(18), 10):
    marks = (-1,) + bars + (18,)
    d = [b-a-1 for a, b in zip(marks, marks[1:])][:10]
    s = sum(d)
    deg = [sum(x for e, x in zip(edges, d) if i in e) for i in range(5)]
    h = [s-deg[i]-deg[j]+2*x for (i,j), x in zip(edges,d)]
    assert sum(h) == 4*s and 0 <= min(h) <= 2
    counts[max(d) > 5][min(h)] += 1
assert counts[0] == {0: 19961, 1: 19567, 2: 3570}
assert sum(counts[1].values()) == 660
assert sum(map(sum, (c.values() for c in counts))) == comb(18,10)
for c in counts:
    print(sorted(c.items()))
```

## Ten checks for the preprint

The main question is whether the test on page 1 is necessary and sufficient for arbitrary allowed multiplicities. Sections 3 and 4 give alternative decisions. Sections 5 and 6 concern the raw six-pair system without the preliminary gcd test.

1. **Input and conventions, (1)–(5).** Check the normalization of the constants, the Plücker identities for Q, the sign of the Wronskians, their degree at infinity and the use of v3.74, v3.76 and v3.77. Check that the gcd of degree eight is necessary for every pivot at completion.
2. **The choice of pivot, (1), (2), (6).** Check the necessary total excess bound, the parity of each triangle sum in the only remaining case of total eight, the squarefree choice in the complementary triangle and the scope of the sharpness example for formal weights.
3. **The sole remainder, (7)–(9).** Check the division by W/C with full multiplicities, the sign and invertibility of the modular quotient, the degree bound on CR and the use of three labels to propagate divisibility. Check c = 0, 1, 2 separately. Include a gcd with a zero at infinity and the exact divisions in recovery.
4. **Prescribed pairs, (10)–(14).** Verify the quadratic representation and within-class congruence, the exclusion of a solution with rho zero, the three-label support argument and the congruences after division by G squared. Check the distinction between any two prescribed tests with (12) and the unmodified quartic system.
5. **Internal tests, (15)–(17).** Verify the truncated local orders in the quotient by gcd(J,W), the implication of homogeneous coprimality and the two uses of the degree bound on C in Corollary 5. Check both implementations using only two rows of P.
6. **Four, five and six pairs, (18)–(19).** Verify the three counting identities, pivot existence and the single-crossing argument. In particular check the passage from equal squares modulo the entire local power to equal values there, using the unit sum. Verify all frequencies in the two tables on page 8 and distinguish the tested and omitted graphs.
7. **Necessity for the 135 sets, (20)–(27).** Check v3.79's hypotheses and scalar normalization, the exclusion of gamma zero, coprimality of U,V, uniqueness of A,B and the retained divisor of degree twenty. Verify that partial deletion changes the retained order used in the two assignments.
8. **Sufficiency and one evaluation, (28)–(29).** Check the homogeneous reconstruction of z from two rows, divisibility in both branches, the coefficient of the mixed term in (22), the polar representation at tested roots, and the nonzero multiple of Q at a false positive.
9. **The other 60 sets, (30)–(31).** Check the exclusion of the zero-scalar case by v3.79, the choice of k in the Chinese remainder construction, the degree bounds on Z, the other z entries and H, and the converse calculation of the scalar. Check that the nonzero-scalar statement applies to all six-pair sets.
10. **Implementation and evidence, (32).** Compare the English and Japanese texts, metadata and direct references. Check the homogeneous gcd and division logic, matrix dimensions, reconstruction, all six program logs, the two builds, PDF comparison and manifest. Separate formal and synthetic tests from global existence. Whether any of the 195 selections admits a false positive remains open. Minimality and priority are unverified.
