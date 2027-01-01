# Zenodo registration

## Title
Generative Structural Theory v3.10 — A Single Exceptional Cell at Six or Seven Bits

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.10

## DOI
10.5281/zenodo.25073586

## Description
For the separated GST family on the 155- and 156-column rings at storage times 62 and 63, this study determines the exact relaxation of cellwise-optimal checkpoint reads at six and seven stored bits. The preceding 45-state obstruction has 140 distinct nonsingleton decoder cells, and no record of any length can attain their optimal prefix lengths simultaneously.

An explicit six-bit record attains the optimum in 139 of these cells. Its only exception is the 15-state triangle T_{6,2}, which requires five read bits instead of four. Thus minimum full-record storage, the minimum number of exceptional cells, the minimum sum of read excesses over the 140 distinct cells, and the minimum maximum read excess are attained simultaneously. Storage is six bits, and the other three minima are all one. The construction also retains every established minimum public-horizon common read length.

If all 137 cells requiring at most five bits must retain their optimal reads, the minimum full-record length is seven bits. A revised seven-bit table makes both 36-state cells optimal in six read bits, leaving the entire 45-state layer X as its sole exception. This is achieved by swapping just two labels, 33 and 65, in the preceding table while preserving all five-bit prefixes. The whole layer then reads seven rather than six bits. Every record preserving all short-cell optima must have X as an exceptional cell, irrespective of its total length; the revised construction shows that no further exception is necessary.

The exception count and total excess are defined over distinct saved-state subsets within one fixed-word hidden layer. They do not count repeated horizons or different words separately and are not expected communication costs. Both constructions extend to the complete separated initial families on the two specified rings. Encoding uses neither the actual decoder history nor the future horizon. In six-bit mode the exceptional decoder pattern occurs at horizons 110 and 111 with history parameter 2; in seven-bit mode it occurs from horizon 114 with history parameter 0. In both cases all three final coordinates have disappeared.

The archive contains complete tables and read profiles, deterministic evidence generation, a verifier separated from construction, the inherited 1,137-node impossibility certificate, direct graph checks, source hashes and reproduction logs. The delivered commands require no SAT or SMT solver. The universal early-storage endpoint remains unresolved between 57 and 61. No classification of every possible six-bit exception, larger-ring sufficiency, or optimum frequency-weighted read cost is asserted. General graph conclusions rely on the prior GST structural classifications. These are author-side reproducibility checks; independent scientific verification remains open.

## Keywords
Checkpoint compression, Prefix compatibility, Exceptional cell, Zero-error coding, Storage-read tradeoff, Finite certificate

## References
1. Okino, K. (2026). Generative Structural Theory v3.0 — Predicting Global States from Local Observations in a Rewiring Graph. SD Lab LLC. DOI 10.5281/zenodo.25053174
2. Okino, K. (2026). Generative Structural Theory v3.1 — Persistent Global Ambiguity under Local Observation. SD Lab LLC. DOI 10.5281/zenodo.25053238
3. Okino, K. (2026). Generative Structural Theory v3.2 — Recovering Local Observation Histories from a Global Snapshot. SD Lab LLC. DOI 10.5281/zenodo.25053272
4. Okino, K. (2026). Generative Structural Theory v3.3 — One Global Checkpoint for Recovering the Initial Graph. SD Lab LLC. DOI 10.5281/zenodo.25053307
5. Okino, K. (2026). Generative Structural Theory v3.4 — Optimal Compression of a Late Global Checkpoint. SD Lab LLC. DOI 10.5281/zenodo.25053332
6. Okino, K. (2026). Generative Structural Theory v3.5 — A Checkpoint Bitstream Optimal at Every Decoding Time. SD Lab LLC. DOI 10.5281/zenodo.25073491
7. Okino, K. (2026). Generative Structural Theory v3.6 — Decoder-Adaptive Reading of a Globally Optimal Checkpoint Record. SD Lab LLC. DOI 10.5281/zenodo.25073511
8. Okino, K. (2026). Generative Structural Theory v3.7 — A Prefix Obstruction to Simultaneously Optimal Checkpoint Reads. SD Lab LLC. DOI 10.5281/zenodo.25073527
9. Okino, K. (2026). Generative Structural Theory v3.8 — Two-History Compatibility for Optimal Checkpoint Reads. SD Lab LLC. DOI 10.5281/zenodo.25073539
10. Okino, K. (2026). Generative Structural Theory v3.9 — A Sharp Ring Threshold and the Cost of Optimal Short Reads. SD Lab LLC. DOI 10.5281/zenodo.25073559
