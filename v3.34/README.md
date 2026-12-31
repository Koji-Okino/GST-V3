# GST v3.34 — Final release

**Two Boundary Tests and Four Exceptions Determine Every Path Direction**  
Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149744 · ORCID 0009-0003-9273-9813

## Main result

For the 1,962 profiles requiring a background change, the direction of the fixed record-3 pair {0,3} has a closed test. The equations c=a-1 and f=1 force the forward direction in 556 cases; b=40-a and e=1 force the reverse direction in 478. Two explicit exceptions add to each class. The remaining 924 profiles allow both. All twenty retained local pairs have the same answer.

A second closed test classifies all 12,656 formal profiles. Matching paths fail precisely on either saturated side with boundary count 1, 3 or 5, together with (21,14,14,5,7). Removing the eleven impossible profiles leaves 1,962 one-change profiles. The standalone predicate reads no classification or witness tables.

Closed counting formulas recover 558,480,924 and explain 558-480=1+2+...+12=78. Completeness is proved by exhaustive finite capacity coefficients, with separate implementations and actual-history checks.

This final release incorporates the user-supplied report of Claude comparison record 48, which reports no new findings and explicitly treats all its checks as drafting-side checks. REVIEW_48.md distinguishes reported checks from release computations. No external scientific replication is claimed. Mathematical results, proof arguments, numerical tables, constructors and certificates are unchanged from draft 01; only release labels, checking metadata and documentation are revised.

## Reproduce

Use Linux or WSL with Python 3.11 or later and g++ supporting C++17. Python numerical dependencies are standard-library only. Keep assertions enabled: no Python -O and no -DNDEBUG. Every numerical process and its children inherit an address-space ceiling of 27,500,000,000 bytes.

```sh
python3 -B code/run.py
python3 -B code/run.py --rebuild
python3 -B code/run.py --rebuild --metrics ../metrics.json
```

The run checks all 12,656 matching and directional coefficient tests, all 1,962 direction classifications, all 125,568 inherited ordered-pair decisions, 18 inherited-file hashes, complete certificate coverage and all 68,403 history inputs. It rebuilds 37 stored examples. With --rebuild it also compiles the separate C++ implementation and compares every capacity coefficient, local contribution and profile count. The default run already regenerates every expected Python table and certificate in memory and compares exact bytes. Package members are not modified. Only the optional explicitly named metrics file is written.

The separate C++ code enumerates all 327,680 labeled capacity assignments and all 104,976 four-event assignments on the common support. It does not read the classification CSV or symbolic local kernels. Both implementations share the finite model and mathematical dependencies.

## Decide and construct

The five positional arguments are a b c e f. Directions are relative to the inherited orientation; forward means 0 -> 3 and reverse means 3 -> 0. The default retained pair is (497,2,139), meaning the interval 571 -> 497 with local paths 2 and 139.

```sh
python3 -B code/criterion.py 21 14 14 5 7
python3 -B code/construct.py 21 14 14 5 7 --direction reverse --out history.json
python3 -B code/construct.py 21 15 15 5 6 --direction reverse
python3 -B code/construct.py 18 15 15 8 3 --direction reverse
python3 -B code/construct.py 21 14 14 5 7 --retained-pair 443 2 373
python3 -B code/construct.py 20 21 20 0 0
python3 -B code/construct.py 20 20 19 1 1
```

The third command rejects the requested direction without switching to a different one. The last two classify a matching profile and an impossible profile. Matching requests construct a matching history; impossible and out-of-domain requests do not produce a history. The default for a one-change request is forward if available and reverse otherwise.

The constructor uses capacity allocations, the recomputed record-3 local table and prescribed tie orders. Its output retains the inherited actual-history input format. A reported full-history distance is computed by the inherited classifier; this version does not minimize that distance or rerun an older global distance solver.

## Files

- paper.tex and GST_v3.34_EN.pdf: English manuscript and source.
- PROOF_ja.md: Japanese proof; the only Japanese-language document. No Japanese PDF is included.
- ZENODO.md: title, five-paragraph description, six keywords and sole direct reference.
- REVIEW.md, REVIEW_48.md, FORMAT.md, VALIDATION.md: review scope, supplied comparison report, exact data formats and executed verification scope.
- code/criterion.py: table-free closed predicate, symbolic kernels and integer capacity coefficients.
- code/construct.py: deterministic witnesses, full-history construction and 37 examples.
- code/verify.py: all finite decisions, complete certificate, inherited full-pair controls and actual histories.
- code/independent.cpp and code/rebuild.py: separate direct assignment/cut enumeration and comparison.
- code/document_check.py and code/run.py: document checks and reproduction entry point.
- Other code and source data: unchanged inherited support, individually identified by data/origin.json.
- results/classification.csv: all 12,656 closed classifications.
- results/counts.csv: exact matching and two mixed-direction allocation counts, not history counts.
- results/coefficients.csv: all 5,044 and 2,984 nonzero capacity coefficients.
- results/local_contributions.csv: the two 27-entry mixed contribution sets.
- data/direction_witnesses.bin: all 2,886 positive fixed-direction witnesses, 40,420 bytes.
- examples/histories.json: 37 saved requests and their results.
- results/verification.json and independent.log: exact summary and separate-program receipt.
- results/pdf_check.json: rendering, fonts and saved-PDF identity.
- results/readback.json, readback_run.log and readback_metrics.json: saved-candidate recomputation.
- SHA256SUMS.txt: every other archive member, including the delivered PDF.

## PDF build

Use TeX Live with mathpazo, helvet, microtype, tikz and hyperref:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
```

The standalone English PDF and the PDF inside the archive use identical bytes. A local recompilation need not reproduce the PDF byte for byte because TeX metadata can vary.

## Placement and limits

Keep the draft and comparison records under `L: ...\V3\v3.34\work\`. Copy the final ZIP and English PDF to both `L: ...\V3\v3.34\` and `G:\マイドライブ\AI\V3\v3.34\`, then read back and compare SHA-256, every manifest entry and standalone/archive PDF identity. Files above 400 MB remain on the PC side only. The author performs the Zenodo upload.

L:/G: placement is a user-side step; neither drive is accessed in this session. The saved-candidate receipt identifies immutable tested inputs. Final sealing adds the readback receipts and updates validation/manifest only. The final delivery is then reopened and every manifest entry and PDF identity checked. It does not assert a self-referential enclosing-ZIP hash.

The direction predicate is asserted only on the one-change class with record 3 alone changed. No supplied history or complete cut assignment is preserved. Other changed locations, two-change realizations and global-distance optimization remain outside the result.
