# GST v3.10 final handoff

Date: 2026-12-12
DOI 10.5281/zenodo.25073586
Creator: Okino, Koji; SD Lab LLC; ORCID 0009-0003-9273-9813

## Results

For N=155,156 and s=62,63, the six-bit record attains 139 of the 140
finite-cell optima. Its sole exception is T_{6,2}, with 15 states and
read length 4 -> 5. Minimum storage is six bits and M=A=D=1, with every
minimum public-horizon common read length retained.

The seven-bit record preserves all 137 short-cell optima and repairs both
36-state cells. Its sole exception is X, with 45 states and read 6 -> 7.
The two-label swap preserves the first five bits. Under all short optima,
X must be exceptional at every record length. These lower bounds are inherited.

## Review and validation

The received ZIP hash matches the review-24 report supplied in the conversation:
91f02c34db30ac5b5d709b45d9fc9eb6fe47cb78a2d8a68fb025304dcb7e776c
All 50 manifest entries and the original standalone/archived PDF match.
The review record and its supporting files were not attached here.

O1: fixed-word scope of jump controls is explicit in the final paper and docs.
O2: the retained failure log and absence of the initial checker source are
explicitly distinguished. No original source was reconstructed.
Mathematical statements, tables and all 16 top-level Python ASTs are unchanged.

All four default commands PASS; all eight evidence/table files are unchanged.
281,260 input/time comparisons; 152,580 exact candidate-set comparisons;
281,260 recoveries per mode; 312,228 additional inherited-jump recoveries;
four relabelled adjacency controls; ten negative controls.
Maximum measured child resident memory: 83,116,032 bytes.
All research entry commands use a 27,500,000,000-byte address-space limit.
Independent scientific verification remains open. Endpoint E remains 57..61.

## Deliverables and placement

GST_v3.10_EN.pdf: 183,162 bytes, six pages.
PDF SHA-256:
e2db0e114e058baf6f113c0bc8eb801cb4426abdaa44208635d738de0709afd0

GST_v3.10.zip: the final full digest is supplied in the delivery message.
The ZIP cannot contain its own final digest. SHA256SUMS.txt covers all other
archive members. The archived PDF equals the separately delivered PDF.
PROOF_ja.md is the only Japanese document; no Japanese PDF is supplied.
Both deliverables are below 400 MB.

Keep the draft and review-24 files in V3/v3.10/work/.
Copy the final ZIP and English PDF into the V3/v3.10 root on L: and the
synced G: My Drive AI/V3/v3.10 root. Read both copies back and compare full
SHA-256 values against the delivery message. These local destinations have
not been accessed from this preparation environment.
Publication to Zenodo is by Koji Okino. ZENODO.md contains the complete
registration wording. FINALIZATION.md records the final changes and provenance.
