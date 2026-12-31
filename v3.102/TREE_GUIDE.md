# Reading a signed-order certificate

The files named tree_NN.json correspond to the first one-based row number of each excluded class in the input. The output rows in results/survivors.txt are numbered afresh. Positions *within* words and all internal list indices start at zero.

## Structure

The top-level array is [row, profile, word, members, contrasts, comparisons, dictionary, root]. The split labels, contrast vectors, residual arcs and comparison entries follow GST v3.101, Section 7, and its two checkers. Contrasts are listed in order. Each contrast appends its forced residual roots, starting with the gap from the last visible mark to the first on the next half-turn if that gap forces a root. Residual indices start immediately after the marks. The two checkers reconstruct these indices separately.

An inner node is ["branch", [a,b], left, right]. Follow the left subtree under premise a and the right subtree under premise b. Both alternatives may hold. A leaf is a list of [dictionary index, integer multiplier] pairs. Equalities can have either sign of multiplier. Inequalities and branch premises have positive multipliers. An entry tagged "split" can be used only if its exact premise occurs on the current path.

## Dictionary and node rules

- "m", "r" and "h" denote the logarithmic equalities from a visible mark, a residual root and both roots of a visible unmarked quadratic. Multiplicity is counted in the last evaluation. The arrays use the GST v3.101 format, without the multiplier.
- A four-point side [a,b,c,d,1,0] gives the base-two logarithm of the absolute diagonal product divided by the absolute product of sides ab and cd. Replacing the final pair by 0,1 chooses ad and bc. The points are strictly cyclic, with comparisons checked before using them.
- A derivative side ["der",g,J,c,q,h,-1] selects the indicated three-term dependence at one common simple zero. The q-th weighted derivative has the opposite sign to the other two. Its absolute value is the sum of their absolute values. Divide that sum by the h-th absolute value and take the base-two logarithm.
- In both cases let U,V be the logs for complementary sides. Then 2^(-U) + 2^(-V) = 1. A dictionary key ["t",u,v,i,j,m] asserts iU + jV ≥ m. The check is (i+j)^(i+j) ≥ 2^m i^i j^j with 0^0 = 1. Indeed, the maximum of x^i (1−x)^j on the unit interval is i^i j^j / (i+j)^(i+j) for nonnegative integer i,j with i+j positive. The endpoint cases also follow from U,V ≥ 0.
- The two possible premises ["p",u] and ["p",v] assert 1−U ≥ 0 or 1−V ≥ 0. At least one holds because at least one summand is at least one half.
- The triangle premises [S,t,j,k,2] and [S,t,k,j,2] use the same unmarked quadratic and three distinct mark positions. With X,Y,Z in the order of GST v3.101 (41), they assert log2(4Y^2/X^2) ≥ 0 or log2(4Z^2/X^2) ≥ 0. This covers X ≤ Y+Z, including equality and the seminorm case of a double root.
- The "pl" and "pu" keys in tree_18.json use 2^405 < 3^256 < 2^406 for a lower or upper bound on 256 log2(3).

Each leaf cancels the exponents of all variable positive factors and all numerical primes other than 2. The remaining exponent of 2 is strictly negative. The product must be at least one, which gives a contradiction at every leaf. No numerical rounding enters the checks.

## A small example

In the word AGkIIbllM, the mark at position 5 is the root of B. The first three contrasts are w, z−w and z. Their relation is w+(z−w)−z = 0. All three vanish simply at that mark. The weighted derivatives have the first sign opposite to the other two, so the absolute derivative of w is the sum of the absolute derivatives of z−w and z. The root node of tree_06.json branches on which of the latter two is at least half this sum. Its two subtrees together have eleven leaves.

## From a branch to its leaves

In results/branch_ranges.tsv, select the original input row and a path. The root is a dot. Read each L or R from the root as a left or right child. Leaves are numbered from one within each tree by visiting the left child first. The columns left_first, left_last, right_first and right_last are inclusive. The last two fields reproduce the exact JSON premises in left and right order. A leaf may use a branch premise only on the corresponding path. Even when a numerical tie satisfies both premises, a leaf belongs to only one subtree.

## Counting four-point placements

Counting distinct ordered quadruples within each tree gives a total of 7,514. A mark occupies its own rank. Each gap between successive marks has four additional slots, enough for every weak order of at most four points. A residual root may use a mark inside its allowed arc. Of 253,606 assignments, 23,965 fail an applicable comparison. The remaining 229,641 pass the strict cyclic order test, which also excludes ties among the four selected points.

Within a gap delete unused slots while keeping the order and ties of its occupied ranks. Marks stay fixed. The comparison tests depend only on this order relative to marks and other points. A gap containing r occupied ranks admits binom(4,r) embeddings. Multiply these numbers over gaps to recover the number of assignments per pattern. The program verifies this multiplicity separately for each pattern. There are 26,076 patterns. Testing both complementary side products per pattern gives 52,152 checks.

| Input row | Quadruples | Before comparisons | Rejected | Slot assignments | Patterns | Side checks |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1,113 | 28,323 | 1,675 | 26,648 | 2,677 | 5,354 |
| 6 | 325 | 11,016 | 1,340 | 9,676 | 1,383 | 2,766 |
| 12 | 597 | 30,990 | 4,825 | 26,165 | 3,485 | 6,970 |
| 13 | 1,170 | 41,284 | 4,465 | 36,819 | 4,158 | 8,316 |
| 14 | 1,047 | 42,573 | 4,915 | 37,658 | 4,461 | 8,922 |
| 18 | 2,017 | 57,682 | 4,925 | 52,757 | 5,285 | 10,570 |
| 21 | 1,245 | 41,738 | 1,820 | 39,918 | 4,627 | 9,254 |
| Total | 7,514 | 253,606 | 23,965 | 229,641 | 26,076 | 52,152 |

For example, the four positions of a single interior point in a gap collapse to one rank when all other points are marks. This produces four slot assignments, one pattern and two side checks. None of these counts measures the number of realizations.

## Verification

Run python3 -B code/treecheck.py and python3 -B code/audit.py. The first checker adds formal exponent vectors. The second uses a separate construction of root positions and checks all allowed placements for each quadruple. Its count of quadruples is distinct within one certificate. Run python3 -B code/order_tables.py for the combined verification and all six table comparisons. Use its --export option with a fresh directory to regenerate the tables. Run python3 -B code/tree_mutations.py to check the response of both verifiers to twelve changes of the proof for row 6.

Run python3 -B code/tree_paths.py to check the two additional tables. To export them, use python3 -B code/tree_paths.py --export ../gst102-paths with a fresh destination.
