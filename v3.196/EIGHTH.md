# Reproducing the eighth coefficient test

All numbered references below are to GST v3.195, DOI 10.5281/zenodo.25783939.
The supplement CROSSCHECK.md of that version gives the normalized recurrence
and the derivation used by the first rank computation.

In a clean extraction with Python and a C++17 compiler, run

~~~
python -B code/screen8.py
python -B code/rank8.py
python -B code/other8.py
~~~

These three checks and the same-prime comparison below are in the main replay. The two rank checks compile
their respective C++ programs in temporary directories. Both require assertions.
The shared Python runner in rank8.py checks primality by trial division and
compares every record with data/cert8.tsv. The reported sums and digests are
diagnostics only. All rows of the table are tab-separated decimal integers
with LF line endings after the header.

## Finite reduction

Use the assumptions of (1) and set $h=8$, $n=7$. The noncoprime range follows
from GST v3.188, Theorem 1, as in Section 4. For a coprime counterexample
of least $e+m$ the sufficient threshold is $m<252$ by (15) and the table
following it. Take $9\le e<m$, $\gcd(e,m)=1$ and $i,j\ge0$. Then
$q=(e-j-1)m-(i+1)e$, $r=ie+jm$ and $k=(i+1)(j+1)$. Enforce $q>m$ and
$k>7$. As in Section 4 this gives precisely the gaps in the range being tested.

Apply the exclusions of Section 4 before its finite lists, including
$\min(m,k)\ge B_e^*$ of (14), descent (30), the pure case (31), and,
for mixed gaps, $e\ge63$, (32), (8) using only the first option in (7),
and (33). Their proofs apply to $n=7$ independently of the lists
for smaller indices. In (30) a counterexample would descend to
a smaller sum of two coprime generators both greater than eight.
This justifies applying the condition to an assumed minimal counterexample.

The first enumeration in screen8.py runs through $e,m,j,i$. For a
partition of $i$ into $g$ positive parts of size at most $c$, the contribution
apart from $2j$ in (8) is minimized by part sizes differing by at most one.
Indeed moving a unit from a larger part to a smaller one decreases the cost
whenever their difference is at least two. For $i=gz+b$, $0\le b<g$,
the cost including $2j$ is
$2j+g(j+z)(j+z+1)+2b(j+z+1)$.
The second enumeration runs through $m,e,A=i+1,B=j+1$.
The strict gap bound gives $B\le e-2-\lfloor Ae/m\rfloor$.
It obtains the minimum by choosing the first block and using the optimal
cost for the remainder. It removes each record once in the set comparison.
Both enumerations have the same mathematical exclusions.

There are 481,371 records, including 287 pure cases. There are 232,733 even
and 248,638 odd values of $r$ counted with multiplicity. The range is
$37\le r\le4087$. The maxima of $e,m,q,k$ are $64,251,11420,900$.
For $k=8$ the counts for $(i,j)=(1,3),(3,1),(7,0),(0,7)$ are 123, 97, 5 and 3.
The full cap of (7) removes another 296 records, leaving 481,075.
This last calculation is diagnostic. Both rank tests use all 481,371 records.

## Matrices and certificates

Use exactly the order and the entries (34) on pages 15 and 16.
The 15 columns range over partitions $\nu$ with parts at least two
and weight at most seven. Order by weight, then lexicographically on
the nonincreasing tuples, with the smallest tuple first. From the
partitions $\lambda$ with parts at least three of weight congruent to
$r-7$ modulo two take the first 17 in the same order. Include the empty
partition when admissible. The maximum even and odd weights used are 12
and 13 respectively. Thus $r-7-|\lambda|$ is nonnegative and even.
The row factor $y_2^{(r-7-|\lambda|)/2} y_\lambda$ has weight exactly
$r-7$ and contains only centered means. The complementary column factor
is $x^{7-|\nu|}y_\nu$.

If a monic candidate of degree and weight seven has zero residue, its
coefficients in the column span give a nonzero null vector, since its
$x^7$ coefficient is $-1$. The entire row factor belongs to the coefficient
algebra by Newton's identities, including orders above $e$. Multiplying by
it preserves zero residue. Applying the socle functional and using (21)
gives the stated null vector. Any nonzero 15 by 15 minor excludes this.

Each row of cert8.tsv lists $e,m,q,i,j,r,k$, a mask and the determinant
residues at 1000000007 and 998244353, respectively. Bit zero of the mask
selects the first row. Use the selected rows in increasing order.
The masks and their counts are

| Mask | Count |
| ---: | ---: |
| 32767 | 479746 |
| 57343 | 1088 |
| 63487 | 532 |
| 118783 | 5 |

Both paths evaluate 122,749,605 matrix entries, of which 108,308,475
belong to the selected minors. Each path gives 481,371 nonzero determinants.
The two primes yield separate tests of nonvanishing. The tests use common
inputs, the same masks and the mathematical identities (22) and (24).

## First computation

rank8.cpp uses $A=e$, $B=m$, $\beta=1$ and
$X_{a,b}=F_{a,b}/r^{\underline{2a+b}}$. With $d=r-2a$ the initial
value is $X_{0,0}=1$, and the recurrences are

$$
\begin{aligned}
X_{a,0}&=(e-1)X_{a-1,0}-2X_{a-1,2}/e\quad(a>0),\\
b(d+1-b) X_{a,b}
&=(e+1-b)(r-m(b-1))X_{a,b-1}\\
&\quad-2a\big((e-b)X_{a-1,b}-(b+1)X_{a-1,b+1}\big).
\end{aligned}
$$

In the second line take $1\le b\le\min(e,d)$. Omit the term multiplied
by $a$ when $a=0$ and use zero in column $e+1$.
The base values for the remaining factors are $X_{a,0}=G(y_2^a)$.
In the notation of CROSSCHECK.md remove the smallest remaining part
$h+2$ using $Dv_i=(v_i-x)^{h+1}-(-x)^{h+1}$. The identity
$D y_2=2y_{h+2}$ isolates the desired term. The remaining terms
increase the exponent $a$ of $y_2$, so $z=r-2a$ decreases.
Each row is reduced against the available pivot rows from the left.
The first nonzero unused pivot admits a row into the mask.
The product of unnormalized pivots is corrected by the inversion
parity of their column indices. This is the determinant in the
selected row order, since ordering the pivots makes the matrix triangular.

## Second computation

other8.cpp uses (24) directly with $A=e$, $B=m$, $\beta=0$.
It obtains the centered base values from (27), which is the
binomial expansion of $y_2^a=(M_2-x^2)^a$ after padding by powers of $x$.
It uses (26), taking the largest remaining part $h+2$ and the derivation
$D_hv_i=v_i(v_i-x)^h$. Here $D_h y_2=2(y_{h+2}+x y_{h+1})$.
Every term on the right decreases the weight outside $x,y_2$.
The code extracts the rows in the supplied mask and eliminates columns
from right to left, swapping rows and accounting for the sign.
Pivot inverses use the extended Euclidean algorithm.

## Reduction and machine integers

The recurrences start at 1. No reduction of the arbitrarily scaled
functional $L$ itself is necessary. The positive factors in their
denominators, including $b$, $d+1-b$, $e$, $2(a+1)$,
and the factorial factors used in the binomial transform, are
below both primes. Pivot inverses are used only on nonzero residues.
Thus either determinant test proves nonvanishing in characteristic zero.

For the supplied inputs $r\le4087$, $e\le64$, $m\le251$, $z\le20$.
A product of two reduced residues is below $1.01\cdot10^{18}$.
In (24) the integer coefficient $(e+1-b)(r-m(b-1))$ has absolute
value below $1.1\cdot10^6$, while $2a(e-\beta b)(d+2-b)$
is at most $64(4088)^2/4$. In the formula for $F_{a,0}$ the two
terms have opposite signs and absolute values below $2.1\cdot10^{18}$.
Each derivation step has fewer than 80 contributions, each with
coefficient of absolute value below 30000 before collection.
The binomial sum reduces individual products before summing at most
2044 residues. These bounds fit the signed 64-bit intermediates.

## Row omissions

The final mask test in screen8.py also checks the rule proved in the paper.
When $e=9$ and $r$ is odd, omit row 12. When $e\le10$ and $r$ is even,
omit row 14 and, if $m=10$, row 13 as well. In all other cases omit
nothing. Take the first 15 rows left. The coefficient identities of
weights 10 and 11 explain the forced omissions. Nonvanishing on the
remaining rows is certified by the two modular computations.

## Same-prime comparison

The main replay runs python -B code/same8.py with the compile flag
-DGST_COMPARE_ENTRIES. In this mode other8.cpp includes rank8.cpp
without its main function and both algorithms use 1000000007.
Each independently generates its row and column indices. The first
algorithm saves all entries in row order before it begins elimination.
The second returns its complete matrix as a vector in the same order.
An equality assertion compares the two vectors of 255 field elements for
each record, including the unused rows. The first algorithm must reproduce
the recorded mask. The second uses that mask. Both signed determinants
must agree, and the Python runner compares the output with the first
residue column of the table. This checks 122,749,605 entries and 481,371
signed minors without writing the matrices to disk.

The two algorithms share the earlier moment identities. Entry agreement
checks their implementation and does not prove those identities.
The second-prime run is a separate test of nonvanishing.

## Direct rational determinants at small complementary weights

The additional check moments196.py uses GST v3.184, equations (8) and
(9). Rescale the free generators to $\Lambda_j=t X^j p_j$,
so their images are $m M_j$. In a product $B$ of weight $b$ the
rule for inserting $\Lambda_1$ multiplies its moment by $m(r-b)$.
For $j>0$, inserting $\Lambda_{j+1}$ gives the moment of

$$
 (em+r-j(e+m))\Lambda_j B+
 e\sum_{a=1}^{j-1}\Lambda_a\Lambda_{j-a}B-mD_j B,
 \qquad D_j\Lambda_l=l\Lambda_{l+j}.
$$

The constant moment is one. In each centered entry, expand $y_l$
as the mean of $(v-M_1)^l$. The total weight is $r$, so the
number of remaining $M_1$ factors is determined by the other
indices. A monomial with $k$ remaining indices at least two of
weight $s$ contributes its rescaled moment times
$(r-s)!/(m^k r!)$ by the first insertion rule. The code uses
a common denominator and evaluates the entire determinant over
the rationals before reducing to either field.

The calculation covers all 32 records with $r\le48$. Its source
identity underlies the two longer computations as well. It
checks the quadratic recurrences and their use on a finite subset.
The direct ideal checks use the defining coefficients alone.

## Shifted columns through complementary weight 60

The second part of moments196.py implements equation (5) of GST v3.190
(DOI 10.5281/zenodo.25757920) for all 139 records with $r\le60$.
Write $x=M_1$. In a homogeneous test, suppress powers of $x$ as in
the definition of $G$. Replace each centered column indexed by $\nu$
with the product of the shifted means $M_j$ for $j$ in $\nu$, with
the same padding. Indeed
$y_j=\sum_{b=0}^j\binom jb(-x)^{j-b}M_b$ with $M_0=1$.
The leading term is $M_j$. All other terms lower the column weight
after omitting the padding. The change in increasing weight order is
unitriangular and preserves the signed determinant.

Expand the centered row factors by the binomial theorem, including
$y_2=M_2-x^2$. For $G(M_{h+1}B)$ of weight $w$, with $B$ a product
of shifted means, the recurrence uses

$$
\begin{aligned}
 (r+1-w)G(M_{h+1}B)
 &=(em+r-h(e+m))G(M_hB)\\
 &\quad+em\sum_{a=1}^{h-1}G(M_a M_{h-a}B)\\
 &\quad-\sum_{M_l\in B}l G(M_{l+h}B_{\widehat l}).
\end{aligned}
$$

The last sum counts repeated factors separately. All recursive calls
lower the remaining weight. Each denominator is a unit modulo the
product of the two primes since $1\le r+1-w\le60$. Reduce the entries
to the two fields before computing determinants. Both residues must
match each record. This calculation uses the earlier moment identity
without the quadratic recurrence or either C++ elimination routine.
