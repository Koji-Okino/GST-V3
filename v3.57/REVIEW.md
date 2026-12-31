# GST v3.57 — Verification guide

The proofs apply to all orders. The finite checks below help reproduce particular algebraic steps, constants and examples.

1. **Normalization.** In (2), B is the average B⁰ of [2]. The scaling x = s²/8 gives c_k = A_k/8^k. Positivity and factorial growth follow from [1, Theorem 1].
2. **Coefficient extraction.** The derivative before extraction is in [1, Section 1]. The factorization following [2, (6)] gives a convolution. Keeping the modulus √v for each power gives v^(m/2) here. The strict bound fixes the sign in (3). See code/identity.py.
3. **Branch endpoints.** Rationalization at v = 1 gives the constant continuation. Differentiating U_m introduces an extra factor 1/m. On any compact interval apply (4) to the tail beyond the active branch points.
4. **First interval.** For 1 < y < 2 discard the negative derivatives for an upper bound. The odd tail is estimated by comparison with integrals on intervals of length two.
5. **Later intervals.** Compare all three upper bounds on [2,3] with the line at each left endpoint. For k ≥ 3 count the odd indices in k < m ≤ 2k + 2. The tail starts at 2k + 3. See code/bounds.py.
6. **Borel crossing.** The first omitted coefficient beyond M gives a strictly positive lower bound even in the limit y ↑ 1. The full first weight supplies the lower bounds for Q and Q′. The theorem makes no necessity claim about that weight.
7. **Laplace crossing.** The sign of (ρ − y)(B − Q) is strictly positive on either side of ρ. The integrable majorant in Section 3 permits differentiation. At the root, the factor relating J′ to the signed error derivative is positive. The free weights have indices 2 through M.
8. **Empty sum.** Convexity and Jensen's inequality give strict increase of xF(x) on (0,5/4]. The unique full first-term crossing excludes later roots at any smaller positive level. See code/bounds.py.
9. **Optimality.** At a switch, exactly two consecutive orders attain the minimum absolute error. The adjacent comparisons exclude any other minimizer. Factorial growth forces the switches to escape every bounded interval.
10. **Numerical checks.** Compare code/roots.py with code/direct.py at all 18 locations. The first uses an inverse integral and the second maximizes the original integrand. See README.md for reproduction and PDF checks.

The small-order zero count for the deviation from linear interpolation lies outside these results.
