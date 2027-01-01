# Generative Structural Theory v3.5
## A Checkpoint Bitstream Optimal at Every Decoding Time

Koji Okino · SD Lab LLC · Research draft 01 · 12 December 2026  
DOI 10.5281/zenodo.25073491

For a fixed public checkpoint time s, one stream is computed from the checkpoint graph without the future decoding time or local history. At every public t >= s, an optimal fixed-length prefix recovers the checkpoint up to isomorphism from the final graph and local history. It therefore preserves the exact initial-candidate set supplied by the whole checkpoint.

Bits are written in transmission order: LEAST SIGNIFICANT FIRST. They are not the usual most-significant-first display of a binary integer. The length is public; the scheme is not a self-delimiting variable-length code.

If the checkpoint graph is discarded and all future horizons must be supported, retain the full stream. Reading fewer bits at one horizon does not reconstruct higher bits that were discarded.

### Reproduce

Python 3.10+ and NumPy are required for the finite checker. The codec itself uses the standard library. Run from the extracted directory with assertions enabled:

    python -B check.py
    python -B make_figure.py

The first command regenerates results.json, horizons_120.csv and horizons_161.csv in memory and requires exact UTF-8 byte agreement. The second regenerates curve.tex and coverage.tex. Compile paper.tex twice with pdfLaTeX to rebuild the seven-page English paper. The compile date and PDF internals can depend on the local TeX installation; compare paper content rather than expecting cross-installation PDF byte identity.

The research run used Python 3.12.16 and NumPy 2.3.5, a 27,500,000,000-byte address-space limit and one OpenBLAS/OMP thread. Initial generation took about 97 seconds and peaked at 104,873,984 resident bytes in that environment. These timings are observations, not resource guarantees for another machine.

To intentionally regenerate evidence, use `python -B check.py --write-evidence`. The default command never overwrites the evidence. Do not use Python's -O option.

### Example: two bits from a frozen five-bit record

    from progressive import encode, prefix_bits, recover, candidate_classes
    from v30_model import start, jump

    n, s, t = 161, 90, 94
    initial = start(n, (1, 2, 4, 1), (44, 50, 34))
    stream = encode(jump(initial, s), s)  # no t or history argument
    prefix = stream[:prefix_bits(n, s, t)]
    descriptor = recover(jump(initial, t), (44, False), prefix, s, t)
    print(''.join(map(str, stream)))
    print(''.join(map(str, prefix)))
    print(descriptor)
    print(list(candidate_classes(n, s, descriptor, (44, False))))

The stream is 11110, its required prefix is 11, and the descriptor is
`((1, 2, 4, 1), (None, 9, 10))`. The candidate list contains this single
word/gap pair. The other example on page 5 has stream 10110 and eight
compatible gap vectors at this checkpoint.

### API and promised inputs

progressive.py exposes:

- `encode(row_s, s)`: the full, immutable tuple of bits.
- `prefix_bits(n, s, t)` and `full_bits(n, s)`: the public lengths.
- `recover(row_t, history, prefix, s, t)`: the canonical checkpoint descriptor.
- `rank_interval(row_t, s, t)`: the offset and width of the enclosing rank interval.
- `candidate_classes(n, s, descriptor, history)`: the inherited exact list iterator.
- `rank_signature` and `unrank_signature`: the new colex rank operations.

N >= 76 and 30 <= s <= t are required. Rows are valid cyclic arrays of the separated family, in any rotation or orientation and any common lane renaming. A full adjacency graph can first be read by v30_graphs.decode. Histories use the established label None before detection, or (first_gap, first_two_lanes_equal) after detection. Inputs to the codec and candidate iterator are promised genuine; invalid-message rejection is not a general graph-validation or security interface. Candidate enumeration can be much larger than the compressed record.

### Files and scope

The English PDF, paper.tex and PROOF_ja.md contain the proof. progressive.py and check.py contain the new construction and its checks. Six model/helper modules are inherited byte-for-byte from v3.4; SOURCES.csv records their hashes, and UPSTREAM_SOURCES.csv preserves the predecessor's source manifest. The archive contains no Japanese PDF.

CHECKS.txt describes the finite coverage. The arbitrary-N proof depends on the previously established GST graph and observation classifications. These are author-side reproducibility checks using inherited helpers. Independent verification remains open.
