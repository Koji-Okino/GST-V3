# Zenodo registration

## Title
Generative Structural Theory v3.5 — A Checkpoint Bitstream Optimal at Every Decoding Time

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.5

## DOI
10.5281/zenodo.25073491

## Description
Can one checkpoint record remain optimally readable when the decoding time is chosen later? For the separated GST family, we construct a single finite bitstream from the checkpoint graph without using the final time or the local history. At every later public integer time, the shortest required prefix has exactly the minimum fixed-length binary cost for that horizon. Together with the final graph and local history, it recovers the checkpoint up to isomorphism and preserves the exact set of compatible initial classes.

The construction orders masked timing coordinates colexicographically. Each final graph supplies a consecutive interval containing all compatible checkpoint ranks. Sending the rank's least significant bits first allows the decoder to select the unique rank in that interval. The theorem holds for every ring with at least 76 columns and every public checkpoint time s ≥ 30, conditional on the preceding GST structural classifications.

For 161 columns saved at update 90, one five-bit record supplies optimal prefixes of 0, 1, 2, 3, 4 and 5 bits as the decoding horizon advances. A two-input example shows that simply truncating the preceding version's code can fail. Supporting arbitrary future horizons requires retaining the full record; the shorter prefixes measure read or transmission cost at a chosen horizon.

The archive includes proofs, executable code and reproducible checks on seven complete finite input families, including all 7,215 initial classes on the 161-column ring. Independent verification remains open.

## Keywords
Graph rewiring, Checkpoint compression, Progressive coding, Zero-error coding, Decoder side information, Colexicographic rank

## References
1. Okino, K. (2026). Generative Structural Theory v3.0 — Predicting Global States from Local Observations in a Rewiring Graph. SD Lab LLC. DOI 10.5281/zenodo.25053174
2. Okino, K. (2026). Generative Structural Theory v3.1 — Persistent Global Ambiguity under Local Observation. SD Lab LLC. DOI 10.5281/zenodo.25053238
3. Okino, K. (2026). Generative Structural Theory v3.2 — Recovering Local Observation Histories from a Global Snapshot. SD Lab LLC. DOI 10.5281/zenodo.25053272
4. Okino, K. (2026). Generative Structural Theory v3.3 — One Global Checkpoint for Recovering the Initial Graph. SD Lab LLC. DOI 10.5281/zenodo.25053307
5. Okino, K. (2026). Generative Structural Theory v3.4 — Optimal Compression of a Late Global Checkpoint. SD Lab LLC. DOI 10.5281/zenodo.25053332
6. Witsenhausen, H. (1976). The zero-error side information problem and chromatic numbers (Corresp.). *IEEE Transactions on Information Theory*, 22(5), 592–593. [https://doi.org/10.1109/TIT.1976.1055607](https://doi.org/10.1109/TIT.1976.1055607)
7. Steinberg, Y., and Merhav, N. (2004). On successive refinement for the Wyner-Ziv problem. *IEEE Transactions on Information Theory*, 50(8), 1636–1654. [https://doi.org/10.1109/TIT.2004.831781](https://doi.org/10.1109/TIT.2004.831781)
