# GST v3.30 — Final preprint

**Two Rule Systems Test Whether the Same Histories Always Maximize the Gap**  
Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149690 · ORCID 0009-0003-9273-9813

This is the finalized distribution following review record 44 supplied by the author. It does not claim completed independent scientific validation. The English paper has 11 pages, three theorems, one lemma, three figures and three directly used references. The Japanese proof is supplied only as `PROOF_ja.md`.

## Main result

In the one-retained-nongraded-record domain of GST v3.29, a fixed pair of actual histories maximizes the gap in every rule system if and only if it has gap 41 in the all-zero system and gap 43 in the system with rows 626, 725 and 756 set to 1, 1 and 2, respectively. All other digits of the latter system are zero. No one fixed system's maximum-attainment test suffices over the full domain.

The complete placement criterion uses the twenty universal local pairs, 41 events, two rectangles of allowed cut pairs, and the inequalities `2*b >= a+e+2` and `2*c >= 42-a+f`. See the paper or Japanese proof for the count definitions. The criterion applies to supplied admissible histories; it does not declare arbitrary formal count arrays realizable.

## Reproduce

Requirements: Linux or WSL, Python 3.11 or later, a C++17 compiler named `g++`. Python uses only the standard library. Assertions must remain enabled. Do not use Python `-O` or C++ `-DNDEBUG`. The programs impose a 27,500,000,000-byte address-space ceiling inherited by child processes. Native Windows Python lacks the required `resource` module; use WSL for these commands.

From the extracted package directory:

```sh
python3 -B code/run.py
python3 -B code/run.py --rebuild
python3 -B code/query.py --example balanced
python3 -B code/query.py examples/reordered_background.json
```

The balanced example returns `universal: true`, inversion count 420 and distance 575 in every system. The reordered-background input returns distance 576 and inversion count 421. For your own input, replace the JSON path; the format is the GST v3.26 distance-query format. Each interval is `[upper_vertex, lower_vertex, initial_path_index, final_path_index]`. The two words list record indices. Unlisted records remain fixed. The `digits` field is not used for a universal classification. Malformed inputs fail validation. Inputs with zero or two retained nongraded intervals, or with a non-event background interval whose two paths differ, receive `outside_scope`, not a universality verdict.

Normal verification checks the closure certificate, terminal inequalities and witnesses, recomputes the inherited six-row scores, rebuilds examples, checks formal count bounds, and audits stored solver results. `--rebuild` additionally regenerates every certificate byte and all terminal witnesses in a temporary directory. The package is not modified by either command.

To rerun the earlier distance implementation, extract the final v3.26 distribution alongside this directory and supply its solver path:

```sh
python3 -B code/run.py --rebuild --solver /path/to/v326/code/distance.py
```

The earlier package must retain its code and data directory structure. This performs 39 fresh queries and compares every result with `results/solver.json`. Without `--solver`, stored comparisons are audited but the external solver is not rerun. The earlier solver is not silently replaced by a new implementation.

To check the source v3.29 distribution and standalone PDF:

```sh
python3 -B code/provenance.py /path/to/GST_v3.29.zip /path/to/GST_v3.29_EN.pdf
```

`results/final_rebuild.log` records the executed rebuild plus external-solver run. Resource measurements are in `results/final_rebuild_metrics.json`. The source identity check is recorded separately. `results/final_readback.log` records verification from a fresh separate copy. These are drafting-side checks sharing prior finite inputs.

## Contents and dependency boundaries

- `paper.tex`, `GST_v3.30_EN.pdf`: English manuscript and PDF.
- `PROOF_ja.md`: full Japanese proof and the scope of each claim.
- `REVIEW.md`: the reported review outcome, its scope and outstanding independent verification.
- `ZENODO.md`: registration text; uploading is performed by the author.
- `data/origin.json`: exact v3.29 source and inherited-file identities.
- Five inherited input tables: `vertices.json`, `sources.json`, `caps.json`, `bridges.json`, `catalogue.json`.
- Three inherited outputs: `v329_candidates.csv`, `v329_scores.bin`, `v329_spectrum.json`.
- `data/closure.zlib`: new certificate, 4,057,772 bytes after decompression.
- `data/terminal_walks.json`: all 160 terminal witness walks, matrices and rule-consistency flags.
- `examples/histories.json`: nineteen actual input pairs with marks, counts and expected classifications.
- `examples/reordered_background.json`: an additional input with differing background paths.
- `code/base.py`, `floors.py`, `cuts.py`: reused v3.29 support code.
- `code/graphs.py`: full union graphs, common walks, support and aggregate counts.
- `code/generate.cpp`, `verify.cpp`: separate generation and inductive closure verification.
- `code/terminal.py`: all terminal inequalities, crossing matrices and coherent necessity walks.
- `code/inherit.py`: fresh computation of all 1,304,064 inherited scores.
- `code/examples.py`, `query.py`: realizations and the actual-history classifier.
- `code/compare_solver.py`, `audit.py`: earlier-solver execution and stored-result audit.
- `code/document_check.py`: manuscript tables and result consistency.
- `FORMAT.md`: binary certificate layout and verification contract.
- `SHA256SUMS.txt`: all other package members, including the delivered PDF.

The global exclusions and the count of twenty local pairs are inherited from the final v3.29 theorem. This package does not rerun that paper's entire global upper-certificate enumeration. The new union-graph certificate proves the placement classification on those twenty pairs. Some union walks switch options at repeated occurrences; they are used only for a lower bound. The forty necessity walks are coherent in the same specified fixed system.

The number 12,656 counts accepted aggregate six-category tuples, not actual histories. Counting all realizable placements or all labeled full histories, and retaining two nongraded records, remain separate questions.

## Paper build

With a normal TeX Live installation including `mathpazo`, `helvet`, `microtype`, `tikz` and `hyperref`:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
```

This regenerates the mathematical manuscript. The delivered PDF can contain delivery provenance metadata; its byte identity is recorded by the manifest. Recompilation is not expected to reproduce that metadata.

## Final placement

Copy the finalized ZIP and English PDF to both `L: ...\V3\v3.30\` and `G:\マイドライブ\AI\V3\v3.30\`, then read back and compare SHA-256 hashes. Retain the draft and review working files in `work\draft01\`. No Japanese PDF is included or needed. Any file over 400 MB must remain on the PC side only. The author performs the Zenodo upload.

The only Japanese-language document is `PROOF_ja.md`. Review and validation records are in English. `results/draft01/` preserves the original run records as historical evidence; current release checks are in `results/final_*` and `results/pdf_check.json`. The finalization changes no mathematical statement, numerical input, proof certificate or computation code.
