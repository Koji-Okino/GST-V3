# Generative Structural Theory v3.93

**A Forced Path of Linear Pair Factors in Degree Nine for Five Binary Forms**

Preprint · 20 December 2026  
Koji Okino, SD Lab LLC  
DOI 10.5281/zenodo.25384311

## Result and limits

If the degree of the gcd of the ten triple Vandermonde products exceeds 18 and the singleton degree is three, the linear pair graph must be the path 4–2–1–3–5 up to relabelling. The full assumptions are on page 1. The proof uses the catalogue of GST v3.92. Both triangle profiles disappear. The proofs for 2 and 16 orders are on pages 4 and 5–7 respectively. Neither requires solving a linear program.

The 66 integer certificates for root sums exclude 256 of the 1,210 signed cyclic orders. After removing overlaps, the sign argument at a shared quadratic factor excludes 12 more, the five-zero test 14 and the path tangencies 56. This gives 338 distinct exclusions. The remaining 872 orders in eight profiles are candidates. Whether degree nine admits an example with gcd degree 19 is open.

## Reading the archive

- `GST_v3.93_EN.pdf` and `paper.tex` contain the English manuscript.
- `PROOF_ja.md` contains the Japanese proof, with the same numbered displays.
- `ZENODO.md` contains the bibliographic information. `REVIEW.md` lists the proof checks and separates the four contributions to the total.
- `data/` contains the two input tables and the integer certificates.
- `code/` contains the checks, the optional discovery program and the typesetting tools.
- `results/` contains eight generated tables, logs and the page comparison record.
- `SHA256SUMS.txt` covers every other file. Paths are relative to the archive root.

## Input

The two tables in `data/` are byte copies of `results/candidates.txt` and `results/survivors.txt` from GST v3.92, DOI 10.5281/zenodo.25384283. The predecessor archive `GST_v3.92_distribution.zip` has SHA-256 `0cc76197ca4d8890ea5bf4edb80ae2d77af83f3dcef29e59e534fd4ec3a4b829`.

| File | SHA-256 |
|---|---|
| candidates.txt | `81ebb23d3be72a9921ee0d42e67c4f8dd2470e1f83dbbdc6ee1b207e881f7b51` |
| survivors.txt | `e54c001172e9fb2640cfef7c98837f24c11908e2279777fe54d485923781c0bc` |

Each candidate record is a 15-digit split profile, a 10-digit residual profile and a count. The letter order A through O is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. Residual degrees use the last ten entries. Each order record is a split profile followed by a case-sensitive word. Row numbers refer to `data/survivors.txt` and start at one. Mark indices start at zero. The half-turn negates signs.

## Reproduction

Run from the archive root on Linux or under WSL. The mathematical checks use only the Python standard library. The reference run used CPython 3.12.16 with assertions enabled. Use a fresh destination for each export, search or build. The main programs use the POSIX `resource` module to limit the address space to at most 27,500,000,000 bytes or the lower inherited limit.

```sh
sha256sum -c SHA256SUMS.txt
python3 -B code/run.py
python3 -B code/example.py
python3 -B code/crosscheck.py
python3 -B code/regression.py
python3 -B code/run.py --export ../tables93
for f in results/*.txt; do cmp "$f" "../tables93/$(basename "$f")"; done
```

The first run of `run.py` checks the eight tables byte for byte. Export generates new copies from the input and certificates. The checks and their corresponding logs have the same base names. Regression tests corrupt only in-memory data or disposable copies. They include controls on the original files.

## Methods

1. `vieta.py` and `second.py` expand the same 66 root-sum certificates in different coordinates. The first rotates to the pole and updates the forced sign. The second works in the input order, uses parity and clears denominators. Both recover the exact rows covered by the profile symmetries. `example.py` separately reconstructs the seven contrasts in (10) using the forced roots to the right. The two full verifiers use the same mathematical lemma.
2. `triangle16.py` checks the four orbits, possible endpoint gaps, cut lists and the three phases. `crosscheck.py` treats all sixteen orders, tracks angles between axes using ranked endpoint offsets and computes phases from roots to the right. The 1,000 cases count triples of allowed gaps over those words.
3. `five.py` tries the residual on 23 first, then 14. It requires at least one admissible event list and the same-branch test for every such list. `crosscheck.py` recomputes all lists for the 72 selected rows. The 690 lists are counted separately by row.
4. `path.py` checks the polynomial reductions for (28) and (32) on integer grids with more points per variable than the separate degree bounds. It reads all 222 arcs in both labellings and checks parity before applying the order tests. The analytic and sign arguments are in the manuscript.

The finite checks do not establish completeness of the input catalogue, the analytic lemmas, novelty or realizability.

## Certificate records

A line of `data/vieta.jsonl` is `[row,profile,word,covered_rows,pole,terms]`. Each term is `[positive_integer,tag]`. An integer tag is a gap beginning at that index. A tag `[a,side]` gives five integral coefficients with sum zero and side +1 or −1. The sign conventions are on page 13. All variable coefficients must cancel and at least one term must be strictly negative.

The 924 terms consist of 290 gaps and 634 bounds or equalities. No solver, tolerance or decimal approximation enters either proof verifier.

### Optional search

The discovery run used NumPy 2.3.5 and SciPy 1.17.0. `search.py` restricts the maximum absolute coefficient to two and tries one representative per orbit. It checks each proposed certificate before writing. Different solver versions may choose different multipliers. Only the supplied integer file is used in the archived results.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B code/search.py ../new93.jsonl
python3 -B code/vieta.py data/survivors.txt ../new93.jsonl
cmp data/vieta.jsonl ../new93.jsonl
```

## Output tables

| Name in results | Fields or meaning |
|---|---|
| candidates.txt | Eight retained profiles in the input format |
| survivors.txt | 872 retained rows in input order |
| excluded.txt | 338 excluded rows in input order |
| index.txt | Input number, profile, word and all assigned test labels |
| flow.txt | Profile, residual degrees, input, new V, new T, new F, new P, excluded, left |
| certificates.txt | Representative number, profile, word, pole, gap count, contrast count, covered rows |
| five.txt | Input number, case, forced interval number from one and all accepted lists |
| path.txt | Input number, positive arc, four-letter order, case and labelling |

`V` is followed by a representative number. `T` covers the sixteen orders in Section 5. `F1` uses the residual on 23 and `F2` uses 14. `P1` through `P3` refer to the three cases in Section 7. The first label in each index row determines the disjoint counts in `flow.txt`. Raw totals 256, 16, 72, 72 become 256, 12, 14, 56. The two-order triangle is included in V.

## Typesetting and PDF comparison

The checks use PyMuPDF 1.26.6 with MuPDF 1.26.11. The reference engine was pdfTeX 1.40.26 with TeX Live 2025/dev/Debian. Install the packages loaded by `paper.tex`, including Palatino, Helvetica, Courier, TikZ, microtype and bookmark. The disabled shell escape warning from epstopdf is expected. The graph is drawn in TeX and uses no EPS conversion.

```sh
python3 -B code/documents.py
python3 -B code/pdf_check.py
python3 -B code/rebuild.py ../build93
python3 -B code/pdf_check.py ../build93
```

The rebuild performs two two-pass builds in separate clean directories with fixed date and time settings. Both originals are 200,581 bytes with SHA-256 `b9378f1e5d842c6e384bbb96708f09755c09c37712a2502c9b4bd432ce370c5a`. The distributed PDF is the 241,935-byte copy retrieved after storage, with SHA-256 `f24ea796505d9af31a239740c664eda3cd8738e9fd6dc003d3e61d3699d51345`. It matches the original on text extraction and RGB rendering at 100 dpi on all 13 pages. See `results/pdf_check.json`. Different engines, fonts or rendering libraries can change these checks.
