# Zenodo registration

## Title
Generative Structural Theory v3.8 — Two-History Compatibility for Optimal Checkpoint Reads

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.8

## DOI
10.5281/zenodo.25073539

## Description
Can an immutable checkpoint record remain optimal in every decoder cell when the future decoding horizon is unknown? For the separated GST family, this study extends the universal consecutive early-storage guarantee from 55 to 57 and narrows its unresolved endpoint to the interval from 57 through 63.

The positive construction applies classical balancing for two laminar set families recursively within prefix classes. It gives a globally injective binary code of length ceil(log2 |X|) whose first ceil(log2 |C|) bits distinguish every member of every cell in either family. A deterministic implementation uses two matchings at each split. The balancing ingredient is established mathematics; the prefix construction is its iterative application.

Fixed-history future cells are laminar because deterministic evolution only merges their fibers. At storage 56 or 57, a hidden first coordinate admits only history values 0 and 1. Together with the visible-first layers, this yields simultaneous cellwise-optimal prefix reads for every ring with at least 76 columns and every storage time from 30 through 57. The minimum full-record length and every minimum public-horizon common read length are retained. The encoder uses neither the actual decoder history nor the future horizon.

A finite certificate with 45 saved states and 146 decoder cells proves impossibility on every ring with at least 155 columns throughout storage times 64 through 77, regardless of total stored length. The certificate checks 726 proof nodes and 7,888 component orientations; all deadlines require at most five prefix bits. At storage 76 and 77 the same constraints apply after a bijective renaming of saved states. Throughout this interval, the full checkpoint and decoder history still recover the initial class.

The archive includes proofs, 112 exact codebooks, the exhaustive impossibility certificate, a verifier separated from the construction, complete initial-family graph checks on six rings, and fixed-word coordinate checks in dimensions four through eight. The general results use the preceding GST structural classifications. Codebook construction, candidate enumeration, computation, request and transport overhead are outside the read-bit objective. The reference implementation has an explicit enumeration limit. These are author-side reproducibility checks; independent scientific verification remains open. The exact universal endpoint within 57 through 63 is not determined.

## Keywords
Checkpoint compression, Decoder side information, Laminar families, Prefix compatibility, Zero-error coding, Finite certificate

## References
1. Okino, K. (2026). Generative Structural Theory v3.0 — Predicting Global States from Local Observations in a Rewiring Graph. SD Lab LLC. DOI 10.5281/zenodo.25053174
2. Okino, K. (2026). Generative Structural Theory v3.1 — Persistent Global Ambiguity under Local Observation. SD Lab LLC. DOI 10.5281/zenodo.25053238
3. Okino, K. (2026). Generative Structural Theory v3.2 — Recovering Local Observation Histories from a Global Snapshot. SD Lab LLC. DOI 10.5281/zenodo.25053272
4. Okino, K. (2026). Generative Structural Theory v3.3 — One Global Checkpoint for Recovering the Initial Graph. SD Lab LLC. DOI 10.5281/zenodo.25053307
5. Okino, K. (2026). Generative Structural Theory v3.4 — Optimal Compression of a Late Global Checkpoint. SD Lab LLC. DOI 10.5281/zenodo.25053332
6. Okino, K. (2026). Generative Structural Theory v3.5 — A Checkpoint Bitstream Optimal at Every Decoding Time. SD Lab LLC. DOI 10.5281/zenodo.25073491
7. Okino, K. (2026). Generative Structural Theory v3.6 — Decoder-Adaptive Reading of a Globally Optimal Checkpoint Record. SD Lab LLC. DOI 10.5281/zenodo.25073511
8. Okino, K. (2026). Generative Structural Theory v3.7 — A Prefix Obstruction to Simultaneously Optimal Checkpoint Reads. SD Lab LLC. DOI 10.5281/zenodo.25073527
9. Nash-Williams, C. St. J. A. (1987). Amalgamations of almost regular edge-colourings of simple graphs. *Journal of Combinatorial Theory, Series B*, 43(3), 322–342. [https://doi.org/10.1016/0095-8956(87)90008-6](https://doi.org/10.1016/0095-8956(87)90008-6)
10. Asano, T., Katoh, N., Obokata, K., and Tokuyama, T. (2003). Matrix Rounding under the L_p-Discrepancy Measure and Its Application to Digital Halftoning. *SIAM Journal on Computing*, 32(6), 1423–1435. [https://doi.org/10.1137/S0097539702417511](https://doi.org/10.1137/S0097539702417511)
