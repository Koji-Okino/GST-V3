# GST v3.124 · Preprint

Koji Okino · SD Lab LLC · 23 December 2026  
DOI 10.5281/zenodo.25530320

The article is `GST_v3.124_EN.pdf`. Its source is `paper.tex`. The Japanese proof in `PROOF_ja.md` has the same 23 numbered displays. See `ZENODO.md` for the publication metadata and `REVIEW.md` for the scope of the checks.

## Reproduction

Run the following commands one at a time in a fresh extraction. Use UTF-8 and keep Python assertions enabled. The recorded environment used Python 3.12, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Both tree checkers use only the standard library. On systems with RLIMIT_AS the scripts apply an address-space ceiling of 27,500,000,000 bytes or a smaller existing limit. Use the same ceiling on other systems.

```sh
python3 -B code/manifest.py ../GST_v3.124_distribution.zip
python3 -B code/replay.py
python3 -B code/rebuild.py ../build124
python3 -B code/pdf_check.py ../build124
```

The manifest lists all 35 other files. The first command also compares all 36 ZIP members with the extraction. The second compares six outputs with the logs under `results/`. It includes the seven mutation tests and the check of the distributed PDF. The last two commands use a new directory outside the extraction for two clean, two-pass builds and compare the results with the recorded TeX output.

With the previous distribution available, run this additional comparison.

```sh
python3 -B code/documents.py ../GST_v3.123_distribution.zip
```

This checks the previous ZIP digest and compares `data/remaining123.json` and `code/cubics122.py` byte for byte. The standard replay verifies the input digest without requiring the earlier archive.

## Input and proof format

The 83 entries of `data/remaining123.json` come from GST v3.123, DOI 10.5281/zenodo.25530280. Its ZIP has SHA-256 `28445d95237c2b1f814fb57a51d0bd26b0f5b4c910ed54c3c5ce5f08f421b4a2`. The previous distribution contains the earlier elimination stages.

All indices start at zero. Each order is [representative, signed word, two doubled letters]. The file `data/trees124.json` contains [input index, tree] pairs. An internal node is [test, left, right]. A leaf is [weights], where weights is a list of [row, signed multiplier] pairs. The row list consists of S, E, H, then one weak row per branch from root to leaf. H contains the common weak rows. Only E accepts negative multipliers. Each leaf uses a positive multiplier in S.

1. Build the shared strict and equality rows from v3.123, (21)–(24). Iterate slot pairs in lexicographic order, retaining first occurrences separately. For each real quadruple, then each linear residual triple, append the two strict comparisons in the order Y, Z to S and the five weak rows (8) to H. The contrast order is lexicographic. Take combinations of visible slots starting immediately after the forced gap. Append the two strict power comparisons after all other strict rows.
2. Build the triangle list from the real quadruples and residual triples in that order. Next take each absent letter in FHIJLNO order, then each increasing triple of slots. Choose X from (9) successively, keeping the other entries in their original order. Let M be the length of this list.
3. Tests 0 through M−1 use equal weights. The next 4M tests use each triangle with the ordered pairs (1,2), (2,1), (1,3), (3,1). The last 10M use each triangle with the pairs in (12), each followed immediately by its reversal. Left means the Y bound in (10), right the Z bound. For (11) multiply the log row by 256. For nonreal roots double the entire log row, including its constant.
4. `check124.py` validates the trees, transfers the exclusion of index 44 to index 18 by reflection and compares the output with `data/remaining124.json`. The second checker, `audit124.py`, reconstructs the old rows and residual triples separately and calculates the branch rows from their indices. It compares the common rows to the primary implementation. Both use the same input data and proof trees.
5. `scale124.py` uses the two quotients in `cubics122.py`. It checks polynomial identities over the integers. The two cases of Theorem 2 are proved in the article.

Linear programming guided the search for tests and supports. Exact nullspace calculations supplied the multipliers. The archive contains the proof data and verifiers. The exploratory search programs are omitted. Verification requires no numerical solver.

## PDF comparison

The archive contains the same PDF as the separate distribution. Storage reserialized the TeX output. The two types of file have separate sizes and digests in `results/pdf_check.json`. The recorded checks compare extracted text and RGB pixels at 100 and 200 dpi on every page.

For another TeX installation, run `python3 -B code/pdf_check.py --visual ../build124`. This still requires the recorded renderer versions, matching text and pixels, and two mutually byte-identical new builds. It reports a difference from the recorded TeX binary without treating that difference alone as a failure.

The build host used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). A private format was built with `fmtutil-user --byfmt pdflatex` using this line in `web2c/fmtutil.cnf`.

```text
pdflatex pdftex language.dat -translate-file=cp227.tcx *pdflatex.ini
```

The format loaded hyphen.tex because language.dat was unavailable. In the private `web2c/updmap.cfg` a Map directive enabled each of cm.map, cmextra.map, symbols.map, latxfont.map, fpls.map and pazo.map. The maps were built with `updmap-user`. A complete TeX installation can use its existing format and maps.
