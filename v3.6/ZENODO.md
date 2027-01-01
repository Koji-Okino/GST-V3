# Zenodo registration

## Title
Generative Structural Theory v3.6 — Decoder-Adaptive Reading of a Globally Optimal Checkpoint Record

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.6

## DOI
10.5281/zenodo.25073511

## Description
Can a globally optimal checkpoint record also be read optimally under the decoder's actual information? For the separated GST family, we normalize timing coordinates by the first coordinate whenever it remains visible at storage. A single finite bitstream is computed from the checkpoint graph without using the future decoding time or local history. It retains the preceding version's minimum full record length and optimal common prefix length at every decoding horizon.

The final graph and local history determine the exact number of compatible checkpoint classes and a potentially shorter prefix read. Whenever the first coordinate is visible at storage or equals zero, this read attains the cell's minimum fixed binary length. In particular, the construction is optimal in every decoder cell at every later horizon for all public storage times from 30 through 55. A 149-column example at storage time 56 establishes the boundary of this construction's universal early-time guarantee; it does not rule out other late-checkpoint codes.

A symbolic family with exactly three compatible checkpoints shows that the preceding rank can require k+1 prefix bits for arbitrarily large k, whereas the normalized rank requires two. For 155 columns saved at update 30 and decoded at update 114, the read falls from four bits to two while the full record remains six bits.

The cost is decoder-selected prefix access to a stored record. Request and transport overhead are outside the model, and supporting arbitrary future horizons requires retaining the complete record. The archive includes proofs, executable code, complete finite-family checks on eight rings, and explicit boundary and counterexample tests. The arbitrary-parameter results depend on the preceding GST structural classifications. Independent verification remains open.

## Keywords
Checkpoint compression, Decoder side information, Adaptive reading, Zero-error coding, Colexicographic rank, Graph rewiring

## References
1. Okino, K. (2026). Generative Structural Theory v3.0 — Predicting Global States from Local Observations in a Rewiring Graph. SD Lab LLC. DOI 10.5281/zenodo.25053174
2. Okino, K. (2026). Generative Structural Theory v3.1 — Persistent Global Ambiguity under Local Observation. SD Lab LLC. DOI 10.5281/zenodo.25053238
3. Okino, K. (2026). Generative Structural Theory v3.2 — Recovering Local Observation Histories from a Global Snapshot. SD Lab LLC. DOI 10.5281/zenodo.25053272
4. Okino, K. (2026). Generative Structural Theory v3.3 — One Global Checkpoint for Recovering the Initial Graph. SD Lab LLC. DOI 10.5281/zenodo.25053307
5. Okino, K. (2026). Generative Structural Theory v3.4 — Optimal Compression of a Late Global Checkpoint. SD Lab LLC. DOI 10.5281/zenodo.25053332
6. Okino, K. (2026). Generative Structural Theory v3.5 — A Checkpoint Bitstream Optimal at Every Decoding Time. SD Lab LLC. DOI 10.5281/zenodo.25073491
7. Witsenhausen, H. (1976). The zero-error side information problem and chromatic numbers (Corresp.). *IEEE Transactions on Information Theory*, 22(5), 592–593. [https://doi.org/10.1109/TIT.1976.1055607](https://doi.org/10.1109/TIT.1976.1055607)
8. Koulgi, P., Tuncel, E., Regunathan, S. L., and Rose, K. (2003). On zero-error source coding with decoder side information. *IEEE Transactions on Information Theory*, 49(1), 99–111. [https://doi.org/10.1109/TIT.2002.806154](https://doi.org/10.1109/TIT.2002.806154)
