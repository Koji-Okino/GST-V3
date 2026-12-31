# Verification by a different derivation

This supplement checks the selected determinants in Section 4 of GST v3.195.
It uses the same triples, the same masks, the residue identity (22) and
a normalized form of (24). It replaces the reductions (26) and (28)
by the derivation below and performs modular elimination directly.
It does not establish the completeness of the lists or reprove the
inputs from earlier papers. The two primes use the same supplementary code.

## Running the check

Compile code/cross195.cpp with C++17 and optimization, leaving assertions
enabled. Run from the extracted root with the decimal prime as the argument.
For example, in a POSIX shell with a temporary build directory, use

~~~
work=$(mktemp -d)
g++ -O3 -std=c++17 code/cross195.cpp -o "$work/cross195"
"$work/cross195" 65537
"$work/cross195" 1000000007
~~~

At 65537 the program verifies every recorded determinant including its sign.
At 1000000007 it checks that the same minor is nonzero. The last column
of each output table is the sum of determinants modulo the indicated prime.
The sums are diagnostic only. Each assertion is checked separately.

## Normalized base values

Use $A=e$, $B=m$ and $\beta=1$ in (23). For $d=r-2a$ set
$X_{a,b}=F_{a,b}/r^{\underline{2a+b}}$ when $0\le b\le\min(e,d)$.
Set column $e+1$ to zero. Dividing (24) by the falling factorial gives

$$
\begin{aligned}
X_{0,0}&=1,\\
X_{a,0}&=(e-1)X_{a-1,0}-2X_{a-1,2}/e\qquad (a>0),\\
b(d+1-b)X_{a,b}&=(e+1-b)(r-m(b-1))X_{a,b-1}\\
&\quad-2a\big((e-b)X_{a-1,b}-(b+1)X_{a-1,b+1}\big).
\end{aligned}
$$

The last line is used at positive $b$, omitting the last term at $a=0$.
The required base value is $X_{a,0}=G(y_2^a)$.

## Another derivation on the shifted roots

For $h\ge1$ put

$$
P(v)=(v-x)^{h+1}-(-x)^{h+1},\qquad
D v_i=P(v_i),\qquad
c_j=\binom{h+1}{j+1}(-x)^{h-j}.
$$

Thus $D=\sum_{j=0}^h c_j\Delta_j$. Centering the roots gives

$$
D x=y_{h+1}-(-x)^{h+1},\qquad
D y_l=l(y_{l+h}-y_{l-1}y_{h+1})\quad(l\ge1).
$$

Apply (22) to each $c_j F$ and sum. Writing
$L(DF)=L(K F)$ gives $K=\sum_j(c_j H_j-\Delta_j c_j)$.
In the next computation take the derivative of $P(v)$ with respect
to its argument holding $x$ fixed. The polynomial
$P(v)/v$ equals $\sum_{b=0}^h(-x)^{h-b}(v-x)^b$.
It follows that

$$
\begin{aligned}
U=\sum_j c_j M_j&=\sum_{b=0}^h(-x)^{h-b}y_b,\\
\sum_j j c_j M_j&=(h+1)y_h-U,\\
-\sum_j\Delta_j c_j&=(h+1)(y_h-(-x)^h).
\end{aligned}
$$

The second line averages $P'(v)-P(v)/v$. The third uses
$\Delta_j x=M_{j+1}$ and the binomial expansion of $(v-x)^h$.
The convolution in (22) averages the divided difference of $P$
over ordered pairs, with the derivative on the diagonal.
Consequently

$$
K=(r-N+s)U-(h+1)(s-1)y_h
  +N\sum_{b=0}^h y_b y_{h-b}-(h+1)(-x)^h.
$$

To compute the value on $x^d y_2^a y_{h+2}B$ of total weight $r$,
where $B$ is a product of the other factors and $d$ is now the
padding exponent, apply this identity to $x^d y_2^{a+1}B$.
Since $D y_2=2y_{h+2}$, this isolates the desired term with
coefficient $2(a+1)$. All remaining terms have at least $a+1$
quadratic factors. The recursion therefore decreases $z=r-2a$
by at least two each time. Normalizing by $L(x^r)$ gives the
values of (34).

The program takes the smallest available part of size at least three,
caches the resulting expressions by $z$ and the remaining parts, and
performs row elimination in the order of the selected rows. All field
divisors other than nonzero pivots are products of positive integers
below both primes. The normalization uses $X_{0,0}=1$ and does not
reduce the scalar $L(x^r)$ itself.

## Integer ranges

For the supplied lists $e\le49$, $m\le169$, $r\le2346$ and
$z\le24$. Products of two reduced residues are below $1.01\cdot10^{18}$.
In the base recurrence the numerator before reduction has absolute
value below $10^{15}$, using $b\le49$. A node has $h\le22$, at most
eight parts of size at least three and $d\le24$. It adds fewer than
70 terms before collection, each with coefficient of absolute value
below 12000 after substituting $r,s,N$. Its sum therefore has absolute
value below $10^{15}$. These ranges fit the signed 64-bit temporaries.
