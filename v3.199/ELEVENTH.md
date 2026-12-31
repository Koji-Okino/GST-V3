# Coprime screen for index eleven

The ordering, arithmetic and digests below refer to `code/screen199.py`.
The screen limits where a minimal counterexample could occur. It does
not enumerate all gaps, and the counts alone give no rank assertion.

## Initial exclusions

Set $h=11$, $n=h-1=10$, $L=n(n+2)=120$. Suppose dependence holds for
a coprime gap with $k>n$, and minimize $e+m$ among such counterexamples.
By GST v3.196, (3) and Theorem 2, the search range is

$$
 12\le e<m< (3n^2+15n+2)/2=226,\qquad \gcd(e,m)=1,
$$

$$
 i,j\ge0,\quad r=ie+jm,\quad q=(e-j-1)m-(i+1)e>m,
 \qquad k=(i+1)(j+1)>10.
$$

In fact $j\le e-3$, and the least nonnegative coefficient of $m$ in a
putative representation of $q$ is $e-j-1$, already too large. Coprimality
also implies uniqueness of $i,j$ since $r<em$.

Use the following tests of GST v3.195, (7), (8), (14), (30)–(33), as in
GST v3.198, TENTH.md, with the new value of $n$.

1. Put $a=\min(10,\max(2,e-11))$. Discard
   $\min(m,k)\ge120+\binom{11-a}{2}$ by GST v3.192, Theorem 1.
2. Discard $m-e\ge12$ together with $(i-e+j+2)(j+1)>10$.
   Replacing $m$ by $m-e$ and $i$ by $i-e+j+1$ preserves the gap and
   keeps the minimum above ten. Reorder the generators if needed.
   Dependence transfers to the smaller pair by GST v3.192, Proposition 2.
3. In a pure case take $(H,M,p)=(e,m,i)$ if $j=0$ and $(m,e,j)$ otherwise.
   Discard $H\ge10+2\lceil p/(M-p-1)\rceil$ by GST v3.195, (31).
   The denominator is positive because $q=H(M-p-1)-M>0$.
4. For mixed cases $ij>0$, discard $e\ge120$ by GST v3.193, Theorem 1.
   Discard $j\ge10$ together with
   $m\ge120+\binom{11-\min(10,\max(1,j-10))}{2}$
   by GST v3.192, Proposition 1.
5. Still in the mixed case, put $c_0=\lfloor(e-\max(10,j))/2\rfloor$.
   Discard $i+1\le c_0$ together with
   $m\ge10+(i+j)(i+j+1)+2i$ by GST v3.195, (33).
   For positive $c$, write $W(c)$ for the minimum of
   $2j+\sum_t(j+c_t)(j+c_t+1)$ over decompositions of $i$ into positive
   parts of size at most $c$. Discard $m\ge10+W(c_0)$ by (8) there.

These tests leave 5,662,587 cases. For mixed cases put

$$
 c=\max\left(c_0,1+\min\left(\left\lfloor\frac{e-12+j}{2}\right\rfloor,
                         \left\lfloor\frac{e-j-1}{4}\right\rfloor\right)\right).
$$

The full cap in GST v3.195, (7)–(8) removes 2,029 cases by $m\ge10+W(c)$.
Then GST v3.196, Proposition 1 removes 2,040,385 cases by
$m\ge12+3i+2j\lceil i/c\rceil$. There remain 3,620,173 cases.

## Pointwise verification of the first three stages

For each coprime pair two enumerations assign a byte to each position
$jm+i$ with $0\le i<m$, $0\le j<e$. They compare all bytes, including
zeros for omitted cases. Values 1, 2 and 3 denote removal by the enlarged
cap, removal by the conductor, and retention, respectively.

* The first enumeration fixes $j$ and computes intervals of $i$. The gap
  condition gives $i<\lfloor((e-j-2)m-1)/e\rfloor$ and $k>10$ gives
  $i\ge\lfloor10/(j+1)\rfloor$. Costs are computed by removing a first
  block and optimizing the remainder. Deleting one node, and its block
  if empty, strictly decreases the cost, so binary search locates the
  transition. To invert the conductor inequality write
  $m-12=g(3c+2j)+b$ with $0\le b<3c+2j$. The last removed index is
  $gc+\max(0,\lfloor(b-2j)/3\rfloor)$, where zero means none.
* The second enumeration fixes $A=i+1$ and loops over positive $B=j+1$
  with $10/A<B\le e-2-\lfloor Ae/m\rfloor$, subject to the exclusions.
  For fixed block count $g$, a transfer from a larger to a smaller block
  strictly lowers cost if the two sizes differ by at least two.
  Thus for $i=gz+b$, $0\le b<g$, the optimal cost is
  $2j+(j+z+1)(g(j+z)+2b)$. Minimize over $\lceil i/c\rceil\le g\le i$.
  No cost calculation is needed if $(2j+2)i+j(j+3)>m-10$, since every
  nonempty decomposition costs at least that much.

## Descent over all containing semigroups

For each remaining source pair consider every distinct coprime target
$12\le E<M$ with $e,m\in\langle E,M\rangle$. Necessarily $E\le e$ and
$M\le m$, since otherwise both old generators would be divisible by $E$.
In particular $E+M<e+m$ and $q>M$. If $q$ remains a gap and its new
minimum $K$ exceeds ten, discard the source case by GST v3.192,
Proposition 2, or GST v3.193, p. 11. Indeed the substitution
$W=Z^{e/E}$ for the universal degree-$E$ polynomial preserves polynomiality
at $m$ and carries each coefficient of $W^{q/e}$ to that of $Z^{q/E}$.
It would give a smaller counterexample.

The source pairs number 6,555, with $e\le121$ and $m\le191$.
Testing the 8,350 coprime targets up to these bounds gives 153,613
strict inclusions. Two methods agree on the entire target set of each
source. One forms all nonnegative linear combinations through 191.
The other builds reachable integers by successive additions of $E$ or
$M$ and intersects the resulting sets of generators for $e$ and $m$.

For every target, two methods also agree on its complete bit mask of
gaps $q>M$ with $K>10$.

* For each $1\le B\le E-2$ use the arithmetic progression
  $q=(E-B)M-AE$ with
  $\lfloor10/B\rfloor<A\le\lfloor((E-B-1)M-1)/E\rfloor$.
  A geometric sum of powers of $2^E$ sets the bits.
* For each generator successively, start with shift equal to that generator,
  take the union of the current bits and their shift, then double the shift.
  Starting at bit zero, this marks all representable integers through the
  Frobenius number $EM-E-M$. Complement within $M<q\le EM-E-M$ and
  clear the gaps with $AB\le10$ explicitly.

The union of the target masks for each source discards 1,406,536 cases,
leaving 2,213,637.

## Reversed conductor and pure cases

For $ij>0$, discard $e\ge12+3j+2i$ by the reversed one-block conductor
in the present paper. The two rectangle widths suffice since
$m-i\ge10+2j$ and $e-j\ge10+2i+2j+2$. This removes 38,502 cases.

For pure cases the additional test $M>2p$ or $pH-10\le M$ removes none.
Indeed $p\ge10$ and $H\ge12$, so the second condition implies the
first. The first gives $\lceil p/(M-p-1)\rceil=1$, already handled by
GST v3.195, (31).

The resulting 2,175,135 cases split into 435 pure and 2,174,700 mixed.
The 18 cases of $k=11$ comprise eight with $(i,j)=(0,10)$ and ten with
$(i,j)=(10,0)$. The ranges satisfy $62\le r\le12915$, $e\le119$,
$m\le191$, $q\le14975$, $11\le k\le3150$.

For the seven decimal fields $e,m,q,i,j,r,k$ in increasing order of
$(e,m,j,i)$, tab separated with LF endings and no header, the SHA-256 is
`ac53cea0e6906ec42fe2f81c9cf33bfdb8b3f08bcbe5264764a36826c9ab8c28`.

## Certificates

The four files data/eleven0.tsv through data/eleven3.tsv are consecutive
shards of a single table, with 550000, 550000, 550000 and 525135 rows.
They use the seven fields above and append the 56-bit row mask and the
signed determinant reduced to its least nonnegative residue at
2147483647 and 2147483629, in that order. Their concatenation has SHA-256

d9321c0b820379d3c2d7ad01f838eabe441758d9034451061b0bcdc0cd70dd17

Each field run checks the input digest against the same value as the
screen. See the paper for the 56 by 42 arrays, ordered masks and the
normalization in (36)–(38). In particular positive columns in (38)
divide by the column index. Only the zero column is converted to a
padded moment by multiplying by the factorial of the remaining weight
and dividing by the factorial of the full weight.

At the first prime eleven.cpp and center.hpp implement the centered
recurrence followed by the derivation on shifted roots
$v\mapsto(v-x)^{h+1}-(-x)^{h+1}$, with a smallest remaining part $h+2$.
The graph first removes all factors of $y_2$ into the quadratic padding.
An echelon basis is stored by pivot column. Pivot products are signed
by the parity of inversions of pivot columns in row order.
At the second prime shifted.cpp uses the uncentered quadratic recurrence,
then convolution with the coefficients of $\exp(-z)$ on factorial-divided
values. This is the binomial expansion of $(M_2-x^2)^a$ after restoring
the factorial. Here a largest part supplies $h+2$ for the derivation
$v\mapsto v(v-x)^h$. The determinant uses the same mask and eliminates
from the right, tracking row swaps. The derivations and identities are
as in GST v3.198 TENTH.md and GST v3.195 (24)–(27) and CROSSCHECK.md.

The two programs share the screen, moment assumptions and quadratic
recurrence. In COMPARE mode both run at the first prime. The test includes
every 251st row counted from one, all masks other than the first 42 bits,
all $k=11$, $r\le70$ or $r=12915$. It compares both bases to scalar
loops, every matrix entry, the greedy mask and the signed determinant
on 11826 rows. For the six inputs through weight 70, moments199.py uses
GST v3.190 (5) directly on shifted powers and expands the centered row.
The shifted column basis changes the columns by a unitriangular
matrix, by weight and then by the leading term of each centered mean.
Each path divides by distinct factors of $r!$. Thus $r!$ times each
entry is integral. The exact determinant reduces to the recorded
answer multiplied by $(r!)^{42}$ in each field.

## Integer arithmetic

The prime checks use trial division. All denominators in the moment
recurrences are at most 14988, and elimination inverts only nonzero
pivots. The programs use loose bounds $e\le121$, $m\le191$, $r\le14986$.
The actual input bounds are tighter.

* Batches of up to 16 with common $e$ are sorted by $r$. Fill unused
  slots with the last input. The largest remaining weight determines
  the loop range. An active column uses its left neighbor and previous
  columns of the same and next indices, within the previous weight
  bound $d'+2$. Column $e+1$ is always zero. Stale entries cannot reach
  active ones. Different slots share no recurrence entries.
* For $p=2^{31}-\epsilon$, with $\epsilon=1,19$, replace an unsigned
  64-bit integer by its low 31 bits plus $\epsilon$ times the high part.
  The residue is unchanged. After one fold the result is below
  $2^{31}+19\cdot 2^{33}$, after two below $2^{31}+19\cdot78<2p$.
  One conditional subtraction suffices.
* In column zero reduce the quadratic multiplier first. Add $2p^2$
  before subtraction. The result lies in $[0,3p^2)$.
  The three absolute multipliers in a positive column are at most
  2800000, $121(14987)^2/4<6800000000$ and 1830000.
  The middle bound uses the maximum of $(2a)(r-2a+1)$ and **requires
  64 bits**. With bias $7100000000p$, intermediate unsigned values
  lie in $[0,7105000000p)$, below $2^{64}$.
* In the scalar audit reduce the inner difference before multiplying
  by $2a$. Each product inside has size below $2000000p$.
  The signed column-zero subtraction has magnitude below $2p^2$.
  The transformed sum has fewer than 7500 reduced terms.
  Each graph step outside the quadratic padding has weight at most
  32, fewer than 150 contributions and uncollected coefficients of
  magnitude below 100000, as is also seen from the two derivations.
  Signed 64 bits suffice. All reduced products in elimination are
  below $p^2$ in magnitude. Extended Euclidean coefficients including
  the final zero-remainder step have magnitude at most $p$.
