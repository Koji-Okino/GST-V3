# GST v3.1 — research draft 02

Persistent Global Ambiguity under Local Observation  
Koji Okino · SD Lab LLC · 11 December 2026  
DOI 10.5281/zenodo.25053238

This package studies the same graph construction and separated-input family
as GST v3.0. It classifies all infinite local histories within the candidates
that match the one-arrival trace through update 30. A history that detects a
second arrival records its first gap and the equality type of its first two
lanes. Further arrivals remain invisible. Exact formulas count distinct global
graphs at each later update within that history class.

For N=120, the 187 initial alternatives split at update 31 into 150, 15 and 22.
The latter two observation classes never split again. Their global states merge
to respectively 3 and 4 possibilities at update 88, persisting at every later
update. These are cardinalities, not probabilities.

## Files

- GST_v3.1_research_draft_02_EN.pdf: eight-page English paper.
- paper.tex, curves.tex, plot.py: paper and exact plot source.
- PROOF_ja.md: Japanese statement, proofs and example.
- forecast.py: exact class and future counts; standard library only.
- observe.py: decoder from a radius-31 ball's adjacency and marked root.
- v30_model.py, v30_graphs.py: unchanged v3.0 model and graph support.
- check.py, results.json: author-side checks and recorded output.
- CHECKS.txt: populations, execution, packaging and scope of checks.
- SOURCES.csv: exact v3.0 archive/member provenance.
- ZENODO.md: registration text.
- RELEASE_NOTES.md: relation to v3.0 and review handoff.
- SHA256SUMS.txt: SHA-256 for every other archive member.

## Reproduce

Use Python 3.10 or later with NumPy installed. Tested with Python 3.12.16 and
NumPy 2.3.5. Run with assertions enabled; do not use python -O.

```
python -B check.py
python -B forecast.py 120 44
python -B forecast.py 120 44 --different --times 31 76 78 88 98
```

The check is read-only with respect to the packaged result. It recomputes and
compares all result fields. The --create option is for an absent results.json
only and refuses to overwrite an existing file. Runtime imports require only
the included Python files and NumPy, with no earlier archive or network access.

To rebuild the paper, run `python -B plot.py`, then run `pdflatex paper.tex`
twice in a normal TeX installation with the packages declared in paper.tex.
The plot uses exact integer counts, without an external plotting dependency.
PDF serialization can vary with the toolchain or storage service. The distributed
PDF is the saved and read-back copy, included byte-for-byte in the ZIP.

## Scope

The input family, fixed ring, synchronous rule and marked observer are supplied.
The decoder is for promised balls from this construction; it does not validate
arbitrary graphs. The encounter dynamics and whole-graph reconstruction are
reused from v3.0 rather than independently reproved here. Finite checks are
author-side; independent verification remains unperformed.

Neither a probability model nor a claim about predicting the physical universe
is supplied. Local indistinguishability itself is a known broader phenomenon;
the claimed contribution is the exact classification and counting in this model.
