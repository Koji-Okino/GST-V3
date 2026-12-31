# GST v3.92 · Preprint

**Linear Pair Graphs in Degree Nine for Five Binary Forms**  
Koji Okino, SD Lab LLC · 20 December 2026 · DOI 10.5281/zenodo.25384283

Theorem 1 follows from the four profiles with three singleton factors in GST v3.91 and the argument through Section 3. The subsequent tests exclude additional signed words. Altogether 156 of 1,366 input words are excluded. Ten of eleven profiles retain at least one word. Realizability remains open.

Section 4 explains when to reverse the outgoing sign at the initial cut. Section 6 identifies all twelve orders satisfying the stated comparison in either labelling. Section 7 uses limiting arguments at the endpoints of each cut. The proofs of the graph restriction and the five exclusion counts use the same catalogue throughout.

## Reproduce the finite calculation

From the directory containing this file, on 64-bit Linux or WSL, run the following commands with assertions enabled. The finite calculation uses the Python standard library. The bundled driver limits its address space to at most 27,500,000,000 bytes. Use Python 3.10 or later. The reference run used Python 3.12.16.

```sh
sha256sum -c SHA256SUMS.txt
python3 -B code/run.py
python3 -B code/run.py --export ../new-tables
for name in candidates survivors excluded index proofs flow
do
    cmp "results/$name.txt" "../new-tables/$name.txt"
done
```

The export directory must be new. The default run compares the six regenerated tables to their archived counterparts. All inputs are local. No solver or numerical tolerance is used for verification.

### Inputs

- `data/candidates.txt` and `data/survivors.txt` are byte copies of the two corresponding files under `results/` in GST v3.91, DOI 10.5281/zenodo.25384244. The source archive was `GST_v3.91_distribution.zip`, SHA-256 `4bc4c8ad4e551855b1a10d06b10bd257ed29a44d6e62fba040357ce0c3a0b3cc`. The two file digests are fixed in `code/run.py`. Earlier reductions are assumed.
- `data/certificates.jsonl` contains the 36 explicit integer sums of Section 5. Each line is a JSON array giving the input line, profile, signed word, degree, covered input lines and terms. Input lines are one-based. Word positions are zero-based and retain their original indices even when a class is omitted.
- Treat all profiles and residual degree strings as text. The order of the fifteen classes is 1, 2, 3, 4, 5, 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. The last ten give the residual order.

### How to read a sum

The Q and D terms have the form `[type,j,coefficients,multiplier]`. Coefficients follow (33), with no doubling convention for mixed terms. The multiplier is empty for degree one and is a pair of indices for degree two. Q terms vanish. Each D term has its orientation included in the coefficients and must be strictly positive. The tuples `["C",a,b,c,d,r,k]` encode the two strict comparisons (10) multiplied by an integer k greater than zero. With r equal to zero use the product on ab and cd. With r equal to one use ad and bc. Subtract the crossing product in each case.

The search used linear programming to find combinations of equalities, oriented inequalities and, in degree two, comparisons of products. Singular quadrics and those with specified gradient are obtained from linear constraints on ten coefficients. One can ask for all collected coefficients to be nonpositive with a strict contribution, then clear denominators and check exactly. The archive provides the resulting sums themselves. Repeating the heuristic search or finding all possible certificates is unnecessary for the stated reduction.

### Code and evidence

| File under code | Purpose |
|---|---|
| run.py | Validate the catalogue, enumerate symmetries, assign disjoint reasons and produce the six tables. |
| hand.py | Normalize the four unsigned orders, verify the seven quadrics at eight anchors and derive (13). |
| certificate.py | Check sums by direct differentiation and signs propagated between visible marks. |
| second.py | Check the same sums by polarization, residual signs at a fixed cut and tuple monomials. |
| arcs.py | Check forced products, (24), the ratios in (28), both orientations and the twelve exclusions. |
| bridge.py | Recompute the two rows of (30), test the lists and check the signs at the shared root. |
| documents.py | Check identifiers, displays, sample words, the table, PDF links, fonts and bookmarks. |
| regression.py | Check all 96 derivative signs from both ends of their arcs and detect 19 faults in memory or temporary copies. |
| rebuild.py | Produce two clean two-pass builds with a fixed timestamp and disabled shell escape. |
| pdf_check.py | Check the distribution, source, build logs, text and rendered pixels. |

The verifiers share the mathematical conditions of Section 5. Agreement checks implementation consistency. The analytic deductions, the earlier catalogue and the sign conventions require separate review.

| File under results | Columns, in order |
|---|---|
| candidates.txt | profile, residual degrees, retained count |
| survivors.txt | profile, retained word in original input order |
| excluded.txt | profile, excluded word in original input order |
| index.txt | original input line, profile, word, reason |
| proofs.txt | representative input line, profile, word, degree, Q count, D count, C count, number of negative coefficients, all covered input lines |
| flow.txt | profile, residual degrees, input, excluded, retained |

The reason codes are `quartet` for Section 3, `sum-i` and `product-i` for Section 5 with representative line i, `arc` for Section 6 and `common` for Section 7. The group sizes in this order are 4, 84, 54, 12 and 2. The groups partition the 156 exclusions. The 1,210 remaining lines consist of 970 with singleton degree two and 240 with singleton degree three.

## Documents and typesetting

The English paper is `GST_v3.92_EN.pdf`, with source in `paper.tex`. The Japanese proof is `PROOF_ja.md`. See `ZENODO.md` for the deposit fields and `REVIEW.md` for the proof checklist and a worked example across the initial cut.

The document tests use PyMuPDF 1.26.6 with MuPDF 1.26.11. The reference PDF was built with pdfTeX 1.40.26 (TeX Live 2025/dev, Debian). See the build logs for packages, fonts and exact arguments. Use a new directory for the builds.

```sh
python3 -B code/documents.py
python3 -B code/regression.py
python3 -B code/pdf_check.py
python3 -B code/rebuild.py ../fresh-build
python3 -B code/pdf_check.py ../fresh-build
```

The distributed PDF was read back from file storage. Its byte digest differs from the common build digest. The two builds are mutually byte-identical, and all eleven pages agree with the distributed PDF in extracted text and RGB pixels at 100 dpi. The machine-readable record is `results/pdf_check.json`. Renderer versions, TeX engines, font files and package versions can affect exact reproduction. The mathematical verification works independently of the typesetting toolchain.
