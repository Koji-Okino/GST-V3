# Zenodo registration

## Title
Generative Structural Theory v3.7 — A Prefix Obstruction to Simultaneously Optimal Checkpoint Reads

## Creator
Okino, Koji  
SD Lab LLC  
ORCID 0009-0003-9273-9813

## Date
2026-12-12

## Version
v3.7

## DOI
10.5281/zenodo.25073527

## Description
Can one immutable checkpoint record attain the minimum prefix read in every decoder cell at every future horizon? For the separated GST family, this study distinguishes a repairable failure of the preceding rank from an obstruction applying to every binary prefix record. Read lengths are determined by decoder side information before any record bits are inspected, and the encoder does not know the future decoding horizon or local history.

A finite certificate with 22 saved states and 54 decoder cells proves impossibility at storage time 78 or 79 on every ring with at least 151 columns, regardless of the total stored length. Its constraints require at most four prefix bits. Proper colorings exist separately at each of the four lengths, but cannot refine one another into a single bitstream. The certificate has 25 proof nodes and checks 87 component orientations.

The complete classification on 76 through 152 columns has exactly four infeasible parameter pairs: 151 or 152 columns, stored at 78 or 79. Every other storage time admits a code retaining the minimum full record length and all optimal common-horizon prefix lengths. This repairs the 149-column storage-56 example: 15 candidates require a four-bit read while full storage remains five bits. A second certificate proves impossibility at storage 66 or 67 on every ring with at least 155 columns, while the full checkpoint and decoder history still recover the initial class. Consequently, the endpoint of a universal consecutive early-storage guarantee lies between 55 and 65; its exact value remains open.

If the decoding horizon is public at storage, a nested-cell construction instead attains every cellwise lower bound for arbitrary parameters without supplying local history to the encoder. The distinction is simultaneous compatibility of the required prefixes across unknown future horizons.

The archive includes proofs, exact finite codebooks, both impossibility certificates, a separately implemented verifier, and complete initial-family checks on eight rings. Request and transport overhead, codebook construction and candidate enumeration are outside the read-bit objective. The general results depend on the preceding GST structural classifications. The supplied checks are author-side reproducibility work. Independent verification remains open.

## Keywords
Checkpoint compression, Decoder side information, Prefix compatibility, Zero-error coding, Finite certificate, Graph rewiring

## References
1. Okino, K. (2026). Generative Structural Theory v3.0 — Predicting Global States from Local Observations in a Rewiring Graph. SD Lab LLC. DOI 10.5281/zenodo.25053174
2. Okino, K. (2026). Generative Structural Theory v3.1 — Persistent Global Ambiguity under Local Observation. SD Lab LLC. DOI 10.5281/zenodo.25053238
3. Okino, K. (2026). Generative Structural Theory v3.2 — Recovering Local Observation Histories from a Global Snapshot. SD Lab LLC. DOI 10.5281/zenodo.25053272
4. Okino, K. (2026). Generative Structural Theory v3.3 — One Global Checkpoint for Recovering the Initial Graph. SD Lab LLC. DOI 10.5281/zenodo.25053307
5. Okino, K. (2026). Generative Structural Theory v3.4 — Optimal Compression of a Late Global Checkpoint. SD Lab LLC. DOI 10.5281/zenodo.25053332
6. Okino, K. (2026). Generative Structural Theory v3.5 — A Checkpoint Bitstream Optimal at Every Decoding Time. SD Lab LLC. DOI 10.5281/zenodo.25073491
7. Okino, K. (2026). Generative Structural Theory v3.6 — Decoder-Adaptive Reading of a Globally Optimal Checkpoint Record. SD Lab LLC. DOI 10.5281/zenodo.25073511
8. Witsenhausen, H. (1976). The zero-error side information problem and chromatic numbers (Corresp.). *IEEE Transactions on Information Theory*, 22(5), 592–593. [https://doi.org/10.1109/TIT.1976.1055607](https://doi.org/10.1109/TIT.1976.1055607)
9. Koulgi, P., Tuncel, E., Regunathan, S. L., and Rose, K. (2003). On zero-error source coding with decoder side information. *IEEE Transactions on Information Theory*, 49(1), 99–111. [https://doi.org/10.1109/TIT.2002.806154](https://doi.org/10.1109/TIT.2002.806154)
