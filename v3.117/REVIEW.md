# GST v3.117 | Proof review and release notes

Koji Okino · SD Lab LLC · 23 December 2026 · DOI 10.5281/zenodo.25492427

## Scope

The final English and Japanese manuscripts retain the mathematical text of research draft 02, including both theorems and all 62 numbered displays. Only their status labels changed. The ZIP includes additional checks of the contact data and an alternative elimination in Section 6. The classification and prior bounds cited in the paper are inputs. The checks described here form part of preparation of the preprint. They do not constitute external peer review.

Record 132 identified a counting error in Section 5 of draft 01. Addendum 01 confirmed the correction in draft 02 and found no new discrepancy in the portions checked. It verified the revised order comparison for u < e, the scaling of the two residuals, and the expansion of coefficient (6,3). It reported separate checks of the supplied programs and indicated the parts left for further review. The records are kept separately. The release checks below address those parts without changing the records.

## Inputs and the conclusion of Theorem 1

The titles and DOIs of all five direct references agree with their archived catalogue entries. Reference numbers here are those of the paper.

* [5], Sections 1, 2 and 5. The field of the normalized forms contains all monic split factors by the homogeneous gcd construction. Conversely rows 1, 2, 4 and 5 of (6) recover w, z, z−y and w−x. This identifies the two coefficient fields. The five coordinates in [5, (3)] are the root of A and the two lower coefficients of each of I and L.
* [2], Theorem 1. The temporary assumption of transcendence degree one implies simplicity and motion of all sixteen roots outside the three fixed marks. There is no such hypothesis on the solutions counted in (62).
* [1], Theorem 1. Under the same temporary assumption, a place in the nonempty pole set of N belongs to all five required pole sets. A pole of a monic factor forces a zero in the primitive reduction at infinity.
* The full replay of [1] against the v3.115 ZIP reproduced all eleven reference logs. It regenerated 4,588 assignments before the joint feasibility tests, 431 rays and 1,161 surviving incidence records. The ten inherited files in this release agree byte for byte with [1]. The current replay requires only the included data and code. Supplying the directory of the preceding release enables a direct archive comparison.

The intersection of the five pole sets is therefore required if the transcendence degree is one. The exclusions below contradict that requirement. The upper bound from [5] gives algebraicity. The image of the five coordinates is countable and semialgebraic. Each coordinate projection is finite since a countable semialgebraic subset of the real line has no interval of positive length. Uniqueness in [5] then gives finiteness. This argument allows repeated roots at transcendence degree zero. It gives no existence assertion.

## Local assignments and normalizations

The data select 154 assignments on 145 distinct rays. There are 20 fixed assignments and 67 reflected pairs. The counts in (11) are 56, 76, 10 and 12. The code now compares the orders of Z, S and lambda computed at zero with those obtained from (8) at one. In particular,
\(Z(1)=2H(1)I(1)/L(1)\), \(S(1)=J(1)L(1)/I(1)\) and
\(\lambda=-J(1)O(1)/(I(1)L(1))\).
The tracked contacts restore the corresponding coefficient orders. The layer tests run on all 154 assignments.

**Section 3.** The equation for FT gives
\(x_T\le\max(x_A+x_I+x_O,x_B+x_L+x_N)-x_F\).
For m = 0 the right side is e, the pole order of a. For m > 0, after deriving d = e = m, it is m, the order of \(s=n^2/j\). Thus the divisions in (15) and (22) are integral. The extra contacts of ray 268 cancel in (14). No division by the residue of the constant term of I or by y is needed to obtain (19)–(21). In the unequal case every factor of the gcd in (27) is nonzero by the conditions on R, the reduced V and the reduced S.

**Section 4.** For all 76 assignments the tracked contacts at zero of the nine splits and Q, Z, S, W and V vanish. Comparing rows 1 and 4 gives \(x_B+x_F=x_H+x_I\). Hence u in (28) is a unit. The sixth equation in (29) bounds the coefficient norm of T since F has constant coefficient one. In the third equation, tO has coefficient order zero. This gives integrality of P even in the 31 assignments in which its primitive reduction meets zero. These statements use multiplicativity of the coefficient norm.

At the residue point (34), the rank is 23 in 26 variables. The six coordinate functionals in D annihilate the entire kernel. Each lies in the row space, which bounds the corresponding order of vanishing below by twice the minimum. The two tests (2,4) and (6,3) were expanded before substituting any leading coefficients. All terms have weight at least three. An order strictly between the first two scales cannot change (37). The two third-order obstructions eliminate the nonzero vector after the quadratic obstruction has forced beta to vanish.

**Section 5.** Data rows start at one after the header. Draft 01 counted four double contacts and six simple contacts. Each group actually has five assignments in four reflection classes.

| Multiplicities of N and O at infinity | Data rows of cones.tsv | Class IDs in row order |
|---|---|---|
| 2, 2 | 816, 818, 820, 822, 824 | 74, 74, 76, 78, 80 |
| 1, 1 | 817, 819, 821, 823, 825 | 75, 75, 77, 79, 81 |

The rank-two contradiction applies to the first group. For the second, (40) gives
\(\alpha-\beta=m-m'=d-d'\) and \(d-d'=m'-m\), so each pair has equal entries. In the surviving slope comparison, (42) gives \(h-j\sim-i/3\) and \(\lambda\sim i/6\). Consequently \(e=2d/3\) and \(\alpha<e/2\) imply \(d+\alpha<2e\). The strict bound from (43) contradicts the leading term \(4i/3\).

**Section 6.** The six oriented classes use 180 ray entries, with 62 distinct rays. The eight equalities in (44) hold on each ray. For each strict bound the difference is nonnegative on every ray and positive on at least one ray per class. The proof uses positive coefficients in the relative interior.

Two corrections made in draft 02 are retained. When u < e, l = e gives \(x_H=d+u-e<d\). If d > u then the order of n exceeds both d and e, so the term −2n dominates in \(Q_0\). Otherwise (45) gives \(\nu(D)=e>\max(x_H,d)\), contrary to \(\Lambda=2d-e\). The other branches were also checked against (7), (44) and (45). In (46) the two linear residuals \(Z(bs),S(bs)\) must be divided by \(b^2\) because their slopes have order u. Thus LZ and IS have divisor \(b^4\) in the scaled equations. The original constant terms have smaller order and disappear.

## Alternative check of the necessary conditions in Section 6

This calculation in code/last117.py avoids the basis (48). After (46)–(47) let \(E_j\) denote the left side minus the right side in row j of (8), in the order specified before (48). Define

\[
X=-2[s^2]E_1/\ell,\quad Y=2[s^3]E_1,\quad
U=[s^2]E_4,\quad V=[s^2]E_5.
\]

Here X, Y, U and V are local names for four coefficients. The division is allowed since \(\ell\ne0\). All four expressions must vanish. Expansion gives
\(2U-X-Y=(h-1)(i\ell-h)\).
If \(h\ne1\), then \(h=i\ell\) and
\(U=\ell(i-1)(i\ell+2i+1)\).
For \(i=1\), \(V=3(1-\ell)\) would give \(h=1\).
In the other case \(i\ne0\), \(h=-2i-1\) and \(\ell=-2-1/i\). Then

\[
\begin{aligned}
i^2X&=(i^2+2i-1)(5i^2+2i-1),\\
i^2V&=-(i+1)(2i^4-3i^3-5i^2-i+1).
\end{aligned}
\]

Their resultant in i is 15,552. This excludes \(h\ne1\). At \(h=1\), \(U=2(i-\ell)\) and substitution of \(\ell=i\) gives \(X=4(i^2+3i+1)\). The remainder from (49) is \(-4i-1\), whose only zero gives \(5/16\) in the quadratic. As another check, adjoining \(v\ell-1\) for an auxiliary variable v and the degree-five coefficient from (49) to the rescaled equations gives the unit ideal over the rationals.

## Residual intersections and counting

The closure chart, prior components and pencil estimates were compared with the indicated sections of [1]–[4]. Reconstructing the ten equations and nine cubics from [1] also reproduced the two restricted polynomials, all 15 and 17 coefficients respectively, their squarefreeness and the required nonvanishing tests.

The invertible elimination minor gives a smooth local chart in each calculation. There the final equation is a nonzero divisor. Permutability of a regular sequence in the local ring allows the actual cut order. Each displayed simple root gives a transverse local intersection with the auxiliary section. The invertible diagonal Jacobian for the separate root variables preserves the distinct points on an open set of parameters. Perturbing the auxiliary sections yields lower bounds on total degree. The numbers 14 and 16 count points, with no assumption that they lie on distinct irreducible components.

* Remove \(4[E]\) after the third quadric. On the residual divisor \(g=0\), the fourth quadric is \(a^2\) times a unit. Its contribution is at least \(2\cdot14=28\).
* Remove \(2[\Sigma_1]\) after the fourth quadric. On \(G=0\), the first general cubic is r times a unit. Its contribution is at least 16.

The second set of centers has \(ab\lambda\ne0\), \(n=o=0\) at its generic points. This excludes E, its new threefolds and the earlier components specified in Section 8. The homogeneous closure equations on the other two quadrics are needed here. The choices can be made for each fixed pencil hyperplane. The two deductions are made at different stages, giving 1,772, 5,284 and finally 15,852. The finite-set estimate in [1] now applies by Theorem 1. The bound of 71,334 counts normalized labelled real realizations.

## Computation and PDF reproduction

The supplied checks compare eight logs. Seventeen negative controls operate only on temporary copies. The final two additions to the test set target the endpoint calculation and the alternative resultant. Restoring the inputs reproduces all eight logs. Use README.md for the commands.

For both drafts Addendum 01 reports identical pairs of fresh builds under TeX Live 2023 and matches of extracted text and 100 dpi RGB pixels on every page. The comparison with the recorded TeX Live 2025/dev binary returned exit code 1. That result is preserved as a binary mismatch. On the recorded 2025/dev toolchain two new builds of draft 02 reproduced the archived digest. The toolchains differ, and the tests do not isolate a single cause of the binary difference.

The final distribution uses the header PREPRINT. Its two clean builds are byte-identical. The separately stored PDF and the TeX output have different binary encodings. Their extracted text and rendered pixels agree on all 20 pages. The PDF inside the ZIP is the separately stored copy. See results/pdf_check.json for the separate digests. The default fresh-build check still requires binary equality with the recorded TeX output. The optional visual mode reports a binary difference explicitly.
