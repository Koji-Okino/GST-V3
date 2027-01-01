# Generative Structural Theory v3.6
## Decoder-Adaptive Reading of a Globally Optimal Checkpoint Record

Koji Okino · SD Lab LLC · Final release · 12 December 2026  
DOI 10.5281/zenodo.25073511

One immutable record is computed from the checkpoint graph and public storage time. The encoder does not use the decoding horizon or local history. Its full length and every public-horizon prefix retain the v3.5 global fixed-length optimum.

The new feature is decoder-selected prefix access: the actual final graph and history determine a potentially shorter read. Its exact cell cardinality is `P_j(C-d,s-2d)`. The arithmetic interval read attains the cell's minimum fixed length whenever the first coordinate is still visible at storage or is zero. In particular, every cell at every horizon is optimal when `30 <= s <= 55`.

The uniform early-time guarantee is sharp for this construction. At N=149, s=56, t=108, d=1, the actual cell has 15 checkpoints but ranks 2 and 18 collide in four low bits; five are necessary for this record. This is not a universal impossibility result for other codes at late checkpoints.

### Access model

Bits are in LEAST-SIGNIFICANT-FIRST transmission/read order. Read lengths are determined by side information before any record bits are inspected, and are fixed within a decoder cell. This is not a self-delimiting variable-length code. A remote prefix request may require feedback or protocol overhead; those costs are outside this model. Keep the entire record if arbitrary later horizons must remain possible.

### Reproduce

The finite checker requires Python 3.10+, NumPy, and the POSIX `resource` module (Linux or WSL). It enforces a 27,500,000,000-byte address-space limit and one numerical-library thread. The codec uses the Python standard library and has no POSIX dependency. Do not use Python's `-O` option.

    python -B check.py
    python -B make_figure.py
    python -B check_scope.py

The first command regenerates results.json and three_candidate_gap.csv in memory and requires exact UTF-8 byte agreement. The second regenerates gap_curve.tex and coverage.tex. The third checks the three-candidate example outside Theorem 3's family, distinguishing the cardinality lower bound, exact minimum prefix and arithmetic read length. `--write-evidence` is an explicit initial-generation option; default checks do not replace evidence.

Compile paper.tex twice with `pdflatex -interaction=nonstopmode -halt-on-error -jobname=GST_v3.6_EN paper.tex` to rebuild the English paper. PDF bytes may depend on the TeX installation and build timestamp. The delivered standalone PDF and the PDF inside this archive are identical; SHA256SUMS.txt covers every other archive member. RELEASE_NOTES.md records the final editorial changes and their scope.

### Example: three candidates with two-bit reads

    from adaptive import encode, cell_info, recover
    from v30_model import start, jump

    n, s, t = 155, 30, 114
    initial = start(n, (1, 2, 4, 1), (58, 34, 32))
    saved, final = jump(initial, s), jump(initial, t)
    stream = encode(saved, s)
    info = cell_info(final, (58, False), s, t)
    prefix = stream[:info['read_bits']]
    descriptor = recover(final, (58, False), prefix, s, t)
    print(''.join(map(str, stream)))  # 010000
    print(''.join(map(str, prefix)))  # 01
    print(info['cardinality'])       # 3
    print(descriptor)                # ((1, 2, 4, 1), (7, 8, 8))

The old ranks for this three-candidate cell are 35,43,44, requiring four low bits. The new ranks are 0,1,2, requiring two. Both full records have six bits. More generally, Theorem 3 constructs three-candidate cells requiring k+1 old prefix bits versus two normalized bits for every k>=1.

### API

- `encode(row_s,s)`: full horizon-independent record.
- `cell_info(row_t,history,s,t)`: actual cardinality, enclosing width, normalization shift, cell lower bound and arithmetic read length.
- `read_bits(row_t,history,s,t)`: arithmetic read length.
- `recover(row_t,history,bits,s,t)`: recovery from that adaptive prefix.
- `recover(...,mode='global')`: recovery from the unchanged public-horizon prefix length of v3.5.
- `candidate_classes(n,s,descriptor,history)`: inherited exact initial-class iterator.
- `minimum_residue_bits(ranks)`: diagnostic exact minimum for an explicitly enumerated rank set. This does not compute a new optimal code.

Rows and history labels are promised genuine. The cache returns copies of information dictionaries. A normalized threshold can be negative; it is a counting threshold, not an evolution time. The arithmetic codec does not enumerate candidate sets.

### Scope and provenance

The arbitrary-N proof depends on the established GST graph and observation classifications. Seven modules are inherited byte-for-byte from v3.5. SOURCES.csv records the source archive and member hashes; UPSTREAM_SOURCES.csv preserves its source manifest. PROOF_ja.md is the Japanese proof; no Japanese PDF is included.

The full-family checks use direct lane evolution and actual local windows. The relabelled full-adjacency samples use the inherited jump and graph reader. The k=1..128 tests are integer-coordinate checks of a symbolic family, not enumerations of enormous rings. These are author-side reproducibility checks. Independent verification remains open.
