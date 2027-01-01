# Zenodo registration

## Title
Generative Structural Theory v3.9 — A Sharp Ring Threshold and the Cost of Optimal Short Reads

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.9

## DOI
10.5281/zenodo.25073559

## Description
For the separated GST family, this study identifies a sharp ring threshold for simultaneous cellwise-optimal checkpoint reads at storage times 62 and 63. Such reads are possible exactly on rings with 76 through 154 columns. A 45-state, 140-cell finite obstruction proves impossibility on every ring with at least 155 columns throughout storage times 62 through 77, irrespective of total record length. The universal consecutive early-storage endpoint is narrowed from 57 through 63 to 57 through 61; its exact value remains open.

Eight exact codebooks cover the hidden three-coordinate layers below the threshold. Together with interval residues and normalized colex ranks for the other layers, they give one horizon-independent record for every storage time from 30 through 63 on rings with at most 154 columns. Minimum full-record and public-horizon common read lengths are retained. A further 45-state codebook proves all-cell optimality through storage 61 on the 155- and 156-column rings, whose consecutive endpoint is therefore exactly 61. The encoder uses neither the actual decoder history nor the future horizon.

The negative certificate contains 1,137 proof nodes and checks 29,622 component orientations, including all 16,384 root orientations after child-label symmetry is fixed. A verifier separated from the search reconstructs the genuine row and triangle cells and checks every branch. The same constraints embed into larger rings and later storage times; the saved-state renaming at storage 76 and 77 is bijective. Full-checkpoint-assisted initial recovery remains possible throughout the obstruction interval.

On the two boundary rings at storage 62 or 63, all 137 cells requiring at most five bits can still have optimal reads. Every compatible five-bit prefix assignment must place at least three saved states in one prefix class. Preserving all these short-cell optima while recovering every cell therefore requires exactly seven stored bits, although unconstrained full-record recovery requires only six. An explicit seven-bit code has 21 singleton, nine double and two triple five-bit prefix classes. It attains every short-cell optimum and uses seven read bits in the three larger cells, one bit above their six-bit lower bound. For this particular table, the size-36 cell T_{8,1} can also be read in six bits; only T_{7,0} and T_{8,0} require seven. The supplied API retains the uniform seven-bit policy for the three larger cells. This is a conditional storage optimum, not simultaneous optimality in all cells.

The archive contains proofs, exact codebooks, the complete finite certificate, a separate evidence verifier, direct graph checks on six complete initial families, embedding controls, source hashes and reproduction logs. General GST conclusions rely on the preceding structural classifications. Candidate enumeration, codebook construction, computation, request and transport costs are outside the read-bit objective. The reference API is limited to the proved small-ring ranges. The best read excess under a separately imposed six-bit storage limit is not determined. These are author-side reproducibility checks; independent scientific verification remains open.

## Keywords
Checkpoint compression, Prefix compatibility, Zero-error coding, Finite certificate, Storage-read tradeoff, Ring threshold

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
10. Nash-Williams, C. St. J. A. (1987). Amalgamations of almost regular edge-colourings of simple graphs. *Journal of Combinatorial Theory, Series B*, 43(3), 322–342. [https://doi.org/10.1016/0095-8956(87)90008-6](https://doi.org/10.1016/0095-8956(87)90008-6)
11. Asano, T., Katoh, N., Obokata, K., and Tokuyama, T. (2003). Matrix Rounding under the L_p-Discrepancy Measure and Its Application to Digital Halftoning. *SIAM Journal on Computing*, 32(6), 1423–1435. [https://doi.org/10.1137/S0097539702417511](https://doi.org/10.1137/S0097539702417511)
