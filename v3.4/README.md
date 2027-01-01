# Generative Structural Theory v3.4
## Optimal Compression of a Late Global Checkpoint

Koji Okino · SD Lab LLC · Research draft 01 · 12 December 2026  
DOI 10.5281/zenodo.25053332

For the separated GST family, the decoder recovers the checkpoint graph up to isomorphism using the symbol, the final graph and the actual local history. This identifies exactly the same list of possible initial classes as storing the complete checkpoint.

### Run from the extracted directory

Use Python 3.10+ for the codec and NumPy for the finite checks. The defaults below leave Python assertions enabled.

    python -B check.py
    python -B make_figure.py

The first command regenerates three evidence files in memory and compares their UTF-8 bytes with the supplied versions. The second rebuilds curve.tex and coverage.tex from those files. Compile paper.tex twice with pdfLaTeX to rebuild the English paper. Common LaTeX packages used are listed at the top of the source.

### A two-input collision

    from late_checkpoint import alphabet, encode, recover, candidate_classes
    from v30_model import start, jump

    n, s, t = 120, 78, 98
    word, gaps = (1, 2, 4), (44, 34)
    initial = start(n, word, gaps)
    token = encode(jump(initial, s), s, t)
    final_history = (44, False)
    desc = recover(jump(initial, t), final_history, token, s, t)
    print(alphabet(n, s, t), token)
    print(list(candidate_classes(n, s, desc, final_history)))

The first line prints 6 and 0. The list contains the same word paired with (44,32) and (44,34). At s=77 the selected input is a singleton.

### Codec and input convention

late_checkpoint.py exposes alphabet(n,s,t), redundancy_time(n,t), encode(row_s,s,t), recover(row_t,history,token,s,t), and candidate_classes(n,s,descriptor,final_history). The number of columns and both integer times are public, with N >= 76 and 30 <= s <= t. Rows are valid cyclic arrays in the separated family, with octal digits in either orientation and any common lane renaming. The final history is its established finite label, None before detection or (first_gap, first_two_lanes_equal) after detection. The decoder returns the canonical word and one timing entry per gap, marking completions with None. The descriptor specifies the checkpoint up to graph isomorphism. The list iterator assumes a genuine descriptor and its genuine final history. Its output can be much larger than the compressed message. The APIs operate on promised inputs.

### Contents

- The English PDF, paper.tex and PROOF_ja.md contain the theorem, constructive proof and examples.
- late_checkpoint.py implements the new codec. check.py exercises it on finite graph families and additional formula checks. finite_model.py retains the direct-update and observation helpers from v3.3.
- checkpoint.py, v30_model.py, v30_graphs.py and observe.py are inherited dependencies. SOURCES.csv lists the exact upstream files and SHA-256 values.
- results.json, timeline_120.csv and timeline_161.csv contain the machine-readable evidence. CHECKS.txt describes its scope.
- ZENODO.md contains registration text. SHA256SUMS.txt covers every other ZIP member.
