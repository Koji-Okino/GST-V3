# GST v3.51 · Release notes and review checklist

Review 65 identified a stale call that compared a previous version’s table against the current profile.csv. Running the original read-only command reproduced the assertion failure. The released script generates the fixed-width and scaling limits once. It counts grid comparisons, balanced-block checks and spectral checks as they finish. The two CSVs and numerical log are unchanged. The paper keeps the same mathematical content.

## Review checklist

1. Compare the path weights, indices, run bounds and square identity with [1] and [2]. Check the sign and constant in A.
2. Audit the variation of e, its exact forward difference, endpoint shifts and the uniform O((d+1) log m) estimate.
3. Check the chain spectrum, parity, d=0,1,2 and the fixed-width limits.
4. Check the injection of bounded-width return walks for growing gaps below the square root, including endpoints and cumulative rounding.
5. At d ∼ s√n verify the factor 1/2 in (2), probabilistic normalization, killing, unmatched level crossings and horizontal Taylor error.
6. Audit the reverse inequality using balanced words, entrance costs, clipping, connectors, end cells, and the order of the four limits. Check that no path is counted twice.
7. Above √n check the discarded length, uniform sublinear run count, entropy bound and tail in (3).
8. At d ∼ t n^(3/4) audit the local coefficients, rounded endpoints and cost integral. Check t=0 with d/√n diverging separately.
9. Check the five-row subsequence argument, strict decrease and endpoint limits of Psi, and the exact-arithmetic discretization bound. Distinguish the two smaller scales from the leading transition of [2].
10. Reproduce the integer and rational tests, both CSVs, numerical log, tables and PDF. Compare the Japanese proof, title, references, DOI, metadata and hashes. Assess novelty and convergence rates separately.
