# Reproducing the ninth coefficient test

References follow the paper. The main inputs are GST v3.196 [1],
v3.184 [2], v3.190 [3], v3.188 [4] and v3.195 [5].
Use Python with assertions enabled, python-flint and a C++17 compiler.
In a clean extraction run these commands sequentially.

~~~
python -B code/screen9.py
python -B code/rank9.py
python -B code/other9.py
python -B code/same9.py
python -B code/moments9.py
~~~

Each rank driver uses up to three workers. Set the environment
variable GST_RANK_JOBS to 1 or 2 to reduce concurrency, and CXX to the
compiler executable if it differs from g++. The Python drivers build
executables in temporary directories. They compare every result with
the table, including signs. The reported digests and modular sums are
secondary checks.

## From gaps to the final list

Use $n=8$. Noncoprime pairs follow from [4, Theorem 1]. Among coprime
counterexamples with $k>8$ minimize $e+m$. By [1, Theorem 2] and
[2, Theorem 1] take

$$
 10\le e<m<157,\quad \gcd(e,m)=1,\quad i,j\ge0,\quad
 q=(e-j-1)m-(i+1)e>m,\quad k=(i+1)(j+1)>8.
$$

The complementary weight is $r=ie+jm$. The gap and descent arguments
are those of [1, Section 4], including its index-nine calculation on
page 17. For clarity the precise exclusions are given below.

* Set $a=\min(8,\max(2,e-9))$. Discard $\min(m,k)\ge80+\binom{9-a}2$.
* Discard $m-e\ge10$ together with $(i-e+j+2)(j+1)>8$. This gives
  a smaller pair with the same gap and minimum degree still above eight.
* For $ij=0$ take $(H,M,p)=(e,m,i)$ if $j=0$ and $(m,e,j)$ otherwise.
  Discard $H\ge8+2\lceil p/(M-p-1)\rceil$. The denominator is positive
  by $q=H(M-p-1)-M>0$.
* For $ij>0$ discard $e\ge80$, and discard $j\ge8$ together with
  $m\ge80+\binom{9-\min(8,\max(1,j-8))}2$.
* Still in the mixed case discard $2i+2\le e-\max(8,j)$ together
  with $m\ge8+(i+j)(i+j+1)+2i$.
* Put $c_0=\lfloor(e-\max(8,j))/2\rfloor$. Discard $m\ge8+W(c_0)$,
  where $W(c)$ is the minimum of $2j+\sum_t(j+c_t)(j+c_t+1)$ over
  all decompositions of $i$ into positive parts $c_t\le c$.

These steps apply [5, (7), (8), (14), (30)–(33)] as in [1, pp. 14, 17].
They leave 1,139,329 triples. For mixed gaps put

$$
 c=\max\left(c_0,1+\min\left(\left\lfloor\frac{e-10+j}2\right\rfloor,
                      \left\lfloor\frac{e-j-1}4\right\rfloor\right)\right).
$$

Using the full cap [5, (7)] discard $m\ge8+W(c)$, removing 682.
Next discard $m\ge3i+2\lceil i/c\rceil j+10$ by [1, Proposition 1],
removing another 431,085. These steps do not use any new bound in
the current paper.

The first enumeration uses $e,m,j,i$. For $g$ parts, transferring one
unit from a larger to a smaller part decreases the cost for a difference
at least two. Thus with $i=gz+b$ and $0\le b<g$ the minimum for that
$g$ is $2j+g(j+z)(j+z+1)+2b(j+z+1)$. The second enumeration uses
$m,e,A=i+1,B=j+1$ and $B\le e-2-\lfloor Ae/m\rfloor$. It minimizes
over the first part and adds the optimal cost on the remaining size.
The code compares the sets including the stage of removal for each
triple, then compares the final ordered list with the certificate table.

The final 707,562 triples include 496 pure and 707,066 mixed gaps.
The two parities of $r$ occur 345,510 times (even) and 362,052 times
(odd). The ranges are $10\le e\le81$, $11\le m\le129$, $13\le q\le6698$,
$42\le r\le6630$, $9\le k\le1482$. Of the 43 cases with $k=9$ the
counts for $(0,8),(2,2),(8,0)$ are 5, 32 and 6.

## A certificate for each triple

The file data/cert9.tsv is a tab-separated table of decimal integers
with LF line endings. After $e,m,q,i,j,r,k$ come a mask and the
two signed determinants modulo 1000000007 and 998244353 in that order.
Rows have the order of the first enumeration.

Write $M_l$ for the mean of the $l$th powers of $v_i=\xi_i-T$, with
$\xi_i$ the roots of $W$. Put $x=M_1=-T$, $y_l$ the mean of
$(v_i-x)^l$, and $y_\lambda=\prod_{l\in\lambda}y_l$. Use [5, (20)–(22)]
and [1, (26)] with index nine. The matrix entries are

$$
 G\left(y_2^{(r-8-|\lambda|)/2} y_\lambda x^{8-|\nu|} y_\nu\right).
$$

Order partitions by weight and then lexicographically on nonincreasing
tuples, smallest first. Use all 22 columns of parts at least two and
weight at most eight. Use the first 26 rows of parts at least three
and weight congruent to $r$ modulo two. Include the empty partition
when admissible. Their maximum weights are 14 and 15, respectively.
The rows are centered elements in the coefficient ring, so a zero
residue of a monic candidate would supply a nonzero column relation
by [3, Proposition 1]. Its empty-column coefficient would be one.

Bit zero selects row one. Keep rows in their original order. The mask
selects the first 22 rows after these omissions.

| Condition | Omit | Mask | Cases |
| --- | --- | ---: | ---: |
| $(e,m)=(10,11)$, odd $r$ | 14, 23, 24 | 20963327 | 8 |
| $(e,m)=(10,11)$, even $r$ | 20, 21 | 15204351 | 8 |
| $e=10$, $m>11$, odd $r$ | 14 | 8380415 | 207 |
| $e\le11$, $m>11$, even $r$ | 21 | 7340031 | 696 |
| Otherwise | None | 4194303 | 706643 |

In [1, (27)] the coefficient of $y_b$ is $-a/b$ for parameter $a$.
The identities with $b>a$ remove singleton rows for 11, 12 and 13
as needed. For $a=10,11$ and $b=12,13$, divide by $a$ before
subtracting the 10 identity from the 11 identity. The top singleton
cancels. The coefficient of $y_{b-3}y_3$ is $1/(3(b-3))$. Every
other product without $y_2$ precedes this partition. Factors $y_2$
join the padding and yield earlier rows. The code also verifies all
masks by greedy elimination over the first field.

## Quadratic base values and tail reductions

Both programs implement [5, (24)] with $A=e,B=m$, $d=r-2a$ and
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
columns. The differently normalized recurrence of [5, CROSSCHECK.md]
would have a further denominator $d+1-b$.

* rank9.cpp takes $\beta=1$, updating $d!/r!$ by two reciprocal
  factors at each step. It uses the derivation on shifted roots
  $Dv_i=(v_i-x)^{l+1}-(-x)^{l+1}$ from [5, CROSSCHECK.md].
  Since $D y_2=2y_{l+2}$ this removes a smallest tail part while
  increasing the quadratic exponent elsewhere. Pivot columns are
  chosen from the left. The product of pivots is signed by their
  permutation parity, which accounts for sorting the rows into
  triangular form.
* other9.cpp takes $\beta=0$ and converts to centered quadratic
  powers by the binomial theorem [5, (27)]. The derivation
  $D_l v_i=v_i(v_i-x)^l$ from [5, (26)] removes a largest part,
  decreasing the weight outside $x,y_2$. The prescribed minor is
  eliminated from the right, recording row exchanges. Pivot inverses
  use the extended Euclidean algorithm.

Each method computes 404,725,464 entries, of which 342,460,008 are
in the chosen minors. Each gives 707,562 nonzero determinants.
The common inputs include the enumeration, the residue identity,
the selected rows and the quadratic recurrence. Either field suffices
to certify full column rank in characteristic zero.

## Integer and denominator bounds

The driver checks each prime by trial division. The positive
denominator factors in the formulas, including $b,e$, the factorial
factors through $r$ and $2(a+1)$ in the tail reductions, are below
both primes. We only invert nonzero pivots. The initial moment is
one, with no reduction of an unknown scaling constant.

A product of reduced residues is below $1.01\cdot10^{18}$.
The coefficient $(e+1-b)(r-m(b-1))$ has absolute value below
$850000$. The coefficient $2a(e-\beta b)(d+2-b)$ is at most
$81(6631)^2/4$. Including $2a(b+1)$, the positive-column numerator
has absolute value below $10^{18}$. In the initial column the two
terms before subtraction lie between zero and $3.6\cdot10^{18}$.
Products use signed 64-bit temporaries. In the binomial transform
at most 3316 reduced terms are added. With $r-2a\le23$ in the
tail reductions, there are fewer than 90 contributions per step,
each coefficient below 30000 in absolute value before collection.
These sums also fit the signed 64-bit range.

## Additional comparisons

For all 37 records with $r\le60$, moments9.py independently computes
the two signed determinants from [3, (5)] on shifted means. It expands
the centered row factors and uses shifted columns. In the expansion
of $y_l$ the term $M_l$ has coefficient one, and all other terms
have smaller weight after suppressing $x$ padding. The resulting
column change is unitriangular. The recurrence is evaluated modulo
the product of both primes and determinants are taken separately
in the two fields. This calculation shares the residue pairing and
does not use the quadratic recurrence.

The same script compares both matrices over the first field in a
deterministic sample. Include every 173rd record (numbered from one
after the header), every record with a nontrivial mask, every $k=9$
and both extreme complementary weights. Compilation with
-DGST_COMPARE_9 checks all 572 entries for each sampled triple,
the mask and the signed minor. This particular comparison is
restricted to the sample. The additional same9.py checks all 404,725,464 entries, all masks and all signed determinants.

## Direct ideal membership

Finally moments9.py checks $h=9$ for all $10\le e\le13$,
$e<m\le16$, $\gcd(e,m)=1$ and gaps $m<q\le16$.
In weight $q+9$ use the monomial multiples of the defining relations
and of the first eight Laurent coefficients. Adjoin the ninth
coefficient and compare the two ranks over the rationals after clearing
denominators. Of 24 cases, two are dependent and 22 independent.
All agree with the criterion. This check uses no moment recurrence.

## The boundary at index ten

For Proposition 3, ten197.py takes only the two tests (27) after imposing
the coprime range and the minimum degree condition. It compiles the two
implementations together with GST_TEN and GST_COMPARE_9. It uses the
first prime and repeats with GST_SECOND for the second prime. In each
field it checks all 48 by 30 entries before elimination. It checks
that the selected masks coincide between fields and records the
signed minors. The upper bound on the row weight is 18. The weight
outside the quadratic padding is at most 27. The mask uses a signed
64-bit type. In the tail calculation a term contributes fewer than
100 summands with each coefficient below 30,000 in magnitude.
The smaller limits on the generators and on r also give the preceding
64-bit bounds for the quadratic part. The 120 determinants per prime
are reproduced in results/ten197.log.

For the count only, next197.py takes the formulas for the index-nine
screen with n increased from 8 to 9, using the cutoff 190 and
n(n+2)=99. It checks both enumerations before and after every
additional filter, and matches the k=10 subset against the log of
the preceding test. Only the 120 cases at k=10 are certified here
in the remaining coprime list for index ten.
