# GST v3.68 — Verification guide

1. Section 1 determines the correction coefficients from one value and one partial derivative.
2. The first loop of code/check.py checks all 150 values and 110 full gradients by exact differences.
3. The prime-power proof uses integral expansion without division, including at 2 and 3. Section 3 uses the same expansion at irreducible factors.
4. The example in Section 1 has a vanishing quartic. Among primitive sets through span 50 the 42 vanishing cases all have pair factor 1. The proof allows divisors of 3.
5. Section 2 tabulates the multiplicities. The script checks the coefficient of every split and both weighted right-hand sides for all ten choices of the distinguished pair.
6. For the fourth singleton, the script checks ten permutations of the witness with denominator 24. The fifteen split factors are pairwise coprime, so distinct nonempty splits require distinct primes.
7. When two singleton coordinates vanish, the second weighted sum gives eleven times the objective at most 25. The ten witnesses with denominator 33 meet all constraints at equality of the objective bound.
8. Corollary 3 uses [1, Section 3] and [2, Lemma 2]. The numerical tests do not verify these analytic inputs.
9. The degree enumeration through 15 omits the prior individual upper bound during generation and checks it afterward. The five profiles at degree twelve are necessary candidates only.
10. README.md gives reproduction steps. Finite checks establish neither arithmetic existence nor priority.
