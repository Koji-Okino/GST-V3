# Certificate protocol for index ten

Use the references and assumptions of the paper. This protocol specializes
[1, Section 5 and NINTH.md] to $n=9$ and extends [1, next197.py].
The Python and C++ routines adapt the corresponding sources of [1].
The two loops in screen198.py use separate orders and compare the removal
stage of every input. Encoding a case by four bytes is injective because
$e,m,i,j<190$ and these integers determine all other fields.

## Reduction to a finite list

Noncoprime inputs follow from [4, Theorem 1]. For a coprime counterexample
minimize $e+m$ before applying descent. By [2, Theorem 2] and [1, (3)] use

$$
 11\le e<m<190,\quad \gcd(e,m)=1,\quad i,j\ge0,\quad
 q=(e-j-1)m-(i+1)e>m,\quad k=(i+1)(j+1)>9.
$$

* Set $a=\min(9,\max(2,e-10))$. Discard $\min(m,k)\ge99+\binom{10-a}2$.
* Discard $m-e\ge11$ together with $(i-e+j+2)(j+1)>9$. This gives
  a smaller pair with the same gap and minimum degree still above nine.
* For $ij=0$ take $(H,M,p)=(e,m,i)$ if $j=0$ and $(m,e,j)$ otherwise.
  Discard $H\ge9+2\lceil p/(M-p-1)\rceil$. The denominator is positive
  by $q=H(M-p-1)-M>0$.
* For $ij>0$ discard $e\ge99$, and discard $j\ge9$ together with
  $m\ge99+\binom{10-\min(9,\max(1,j-9))}2$.
* Still in the mixed case discard $2i+2\le e-\max(9,j)$ together
  with $m\ge9+(i+j)(i+j+1)+2i$.
* Put $c_0=\lfloor(e-\max(9,j))/2\rfloor$. Discard $m\ge9+W(c_0)$,
  where $W(c)$ is the minimum of $2j+\sum_t(j+c_t)(j+c_t+1)$ over
  all decompositions of $i$ into positive parts $c_t\le c$.

These steps apply [3, (7), (8), (14), (30)–(33)] as in [2, Section 4].
They leave 2,623,781 triples. For mixed gaps put

$$
 c=\max\left(c_0,1+\min\left(\left\lfloor\frac{e-11+j}2\right\rfloor,
                      \left\lfloor\frac{e-j-1}4\right\rfloor\right)\right).
$$

Using the full cap [3, (7)] discard $m\ge9+W(c)$, removing 1,099.
Next discard $m\ge3i+2\lceil i/c\rceil j+11$ by [2, Proposition 1],
removing another 972,538. These steps do not use any new bound in
the current paper.

After these two exclusions remove $k=10$ by [1, Proposition 3].
The first enumeration uses $e,m,j,i$. For $g$ parts, transferring one
unit from a larger to a smaller part decreases the cost for a difference
at least two. Thus with $i=gz+b$ and $0\le b<g$ the minimum for that
$g$ is $2j+g(j+z)(j+z+1)+2b(j+z+1)$. The second enumeration uses
$m,e,A=i+1,B=j+1$ and $B\le e-2-\lfloor Ae/m\rfloor$. It minimizes
over the first part and adds the optimal cost on the remaining size.
The code compares the sets including the stage of removal for each
triple, then compares the final ordered list with the certificate table.

## Rows, columns and data

The single table data/ten.tsv has no header. Its fields are decimal
integers separated by tabs with LF line endings. In order they are
$e,m,q,i,j,r,k$, the mask and the signed determinant modulo each of
2147483647 and 2147483629, in that order. The mask is a positive integer.
Bit zero selects row one. The 30 selected rows retain their original order.
The table is ordered by $e,m,j,i$. The SHA-256 before removing the
120 boundary inputs (first seven columns only) must be
a9f749b4f433e77a9b1361f9b5c5df141607e3ad57832f61bac11f92ef9d7416
as in [1]. The new table has 1,650,024 rows and SHA-256
95f3d37c248b439541b3ed83a02132f3c097c6063f34157151d370f81c9b2136.

Let $x=M_1=-T$. For a homogeneous $B$ of weight $w\le r$ write
$G(B)=L(x^{r-w}B)$ with $L(x^r)=1$. All 36 by 30 entries are computed
before elimination. Column tuples are partitions of weight at most nine
with parts at least two. Rows are the first 36 partitions of weight
congruent to $r-9$ modulo two with parts at least three. Include the empty
tuple when eligible. Sort by increasing weight and then in lexicographic
order on nonincreasing tuples. Given a row and column, the entry is

$$
 G(y_2^{(r-9-|\lambda|)/2}y_\lambda x^{9-|\nu|}y_\nu).
$$

The exponent is nonnegative as the row weight is at most 18 and $r\ge57$.
The elementary symmetric identities and masks are described in Section 3.
The descent is used to exclude minimal counterexamples only. The list
does not claim to contain all gaps.

## Quadratic base and tail

Both programs implement [3, (24)] with $A=e,B=m$, $d=r-2a$ and
$F_{0,0}=1$. For $a>0$ the initial column is

$$
 F_{a,0}=(e-\beta)(d+1)(d+2)F_{a-1,0}-2F_{a-1,2}/e .
$$

For $1\le b\le\min(e,d)$ use

$$
 bF_{a,b}=(e+1-b)(r-m(b-1))F_{a,b-1}
 -2a\big((e-\beta b)(d+2-b)F_{a-1,b}-(b+1)F_{a-1,b+1}\big).
$$

Omit the final term when $a=0$, set column $e+1$ to zero and use
$F_{a,0}d!/r!$ for the padded value of $(M_2-\beta x^2)^a$.
In particular this recurrence divides by $b$ throughout the positive
columns. The differently normalized recurrence of [3, CROSSCHECK.md]
would have a further denominator $d+1-b$.

For beta one, ten.cpp computes the centered powers immediately.
The plan in center.hpp takes out a smallest tail part using
$D_l v_i=(v_i-x)^{l+1}-(-x)^{l+1}$ as in [3, CROSSCHECK.md].
It signs the pivot product by the inversion parity of the chosen
columns. For beta zero, shifted.cpp computes the uncentered powers
and applies the convolution with the coefficients of $\exp(-z)$
after dividing by the factorial of the quadratic exponent.
Multiplication by that factorial gives the binomial transform
[3, (27)]. The graph takes out a largest tail part using
$D_l v_i=v_i(v_i-x)^l$ from [3, (26)]. The determinant of the given
minor is computed from the right with row exchanges. These derivations
are separate from the lowering operator of Section 2.

## Integer bounds

Each prime is checked by trial division. Every positive factor inverted
before elimination is at most 9993. Only nonzero pivots are inverted.
The ranges are $11\le e\le100$, $12\le m\le160$, $57\le r\le9991$.
All table components are checked before the rank calculations are
accepted. Here are bounds for the batched arithmetic.

* Sort by $e,r$ and group at most 16 inputs with common $e$. Duplicate
  the last input to fill a group. Only $b\le\min(e,d)$ matters at
  each step. Its same-column and next-column predecessors have previous
  bound $d+2$. Column $e+1$ stays zero. Inputs past their last step
  are ignored. Unused entries never enter an active recurrence.
* Write $p=2^{31}-\epsilon$, with $\epsilon=1$ or $19$. For unsigned
  64-bit $v$, replace $v$ by its low 31 bits plus $\epsilon$ times the
  remaining high part. This preserves the residue. After the first fold
  the result is below $2^{31}+19\cdot2^{33}$, after the second below
  $2^{31}+19\cdot78<2p$. At most one subtraction remains.
* Column zero reduces the factor $(e-\beta)(d+1)(d+2)$ before the
  product. Adding $2p^2$ makes the numerator nonnegative and less than
  $3p^2<2^{64}$. In positive columns the three absolute multipliers
  are at most $1600000$, $100(9992)^2/4<2500000000$, and $1010000$.
  The middle bound follows by maximizing $(2a)(r-2a+1)$.
  The corresponding unsigned coefficient fits in 32 bits. Adding
  $2700000000p$ before subtraction gives a nonnegative intermediate
  bounded above by $2703000000p<2^{64}$. After reduction a product
  with a reciprocal is below $p^2$.
* In the scalar audit the same bounds give signed numerators below
  $2^{63}$ in absolute value, including the column-zero difference
  whose two terms are each below $2p^2$. The binomial sum has at
  most 4996 reduced terms. In the tail, the weight outside the quadratic
  padding is at most 27. Each step has fewer than 100 contributions,
  each coefficient before collection below 60000 in magnitude. Products
  and sums fit signed 64-bit integers. Reduced pivot products are
  below $p^2$. The Euclidean inverse uses coefficients of magnitude
  at most $p$.

## What is compared

* both198.py compiles shifted.cpp with BOTH, also including ten.cpp.
  It checks both base tables, all 1,782,025,920 entries, row masks
  and signed minors at the first prime. The direct method chooses rows
  greedily and the reverse method uses the given mask.
* second198.py recomputes every selected minor at the second prime
  using the shifted method. The mask is read from the table.
* sample198.py uses COMPARE to check both bases also by a scalar loop.
  The 9,317 records include every 211th record numbered from one, all
  nondefault masks, $k=11$, $r\le64$ and $r=9991$.
* moments198.py takes the nine rows of weight $r\le64$ and recomputes
  both determinants via [8, (5)] modulo the product of the primes,
  followed by separate determinants in the two fields. The centered
  row factors are expanded. The shifted column basis is related to
  the centered one by a unitriangular transformation, since the leading
  term of each $y_l$ is $M_l$ after ignoring $x$ padding.
* For an additional 41 comparisons the same script uses the defining
  ideal in weight $q+10$. Each Laurent coefficient of weight $w$ is
  scaled by $e^w w!$ before removing common content. It chooses pivot
  rows modulo the first prime, solves in the pivot columns over the
  rationals and checks every coordinate of every discarded row. When
  the target is a pivot, the other discarded rows are checked to have
  zero target coordinate in this basis. This certifies both outcomes.

The finite screens, moment identities and quadratic recurrence are shared
where stated. Neither field comparison amounts to independent peer review.
