# Validation record — GST v3.30 final preprint

14 December 2026 · DOI 10.5281/zenodo.25149690

## Executed finalization checks

| Check | Result |
| :--- | :--- |
| Received draft identities | The 559,371-byte ZIP and 219,332-byte PDF matched the supplied SHA-256 digests. All 48 original manifest entries passed; the standalone and archived PDFs were identical. |
| Unchanged mathematics and code | All 28 files under code/, data/ and examples/ are byte-identical to draft 01. ZENODO.md is also unchanged. The paper changes only its release header and the phrase identifying the review record. |
| Inherited input identities | All eight inherited-file digests matched data/origin.json. |
| Closure certificate | 20 initial conditions, 45,050 labels and 225,532 transition closures passed. The complete 4,057,772-byte certificate and all 160 terminal walks regenerated identically. |
| Terminal proof | 20 support sets, 160 terminal matrices, 5,520 coefficient checks, 40 coherent necessity walks and 2,000 terminal-walk edges passed. |
| Inherited scores | All 1,304,064 score bytes were recomputed. The two test sets had sizes 252 and 60; their intersection was exactly the universal 20. Every setting admitted at least 60 local pairs. |
| Sharp counts and realizations | 1,370,754 formal tuples were examined; 12,656 satisfied the inequalities. The 19 supplied histories and all 13 sharp tradeoff realizations passed. |
| Classifier | 19 supplied histories, 19 reversals and one changed-background input: 39 checks passed. |
| Earlier exact solver | All 39 queries were freshly executed against the retrieved final v3.26 code/distance.py and matched results/solver.json exactly. |
| Changed background path | K=421, distance=576, all-zero lower bound=535 and gap=41 were confirmed. |
| Counterexamples | Single-test gaps (41,42) and (39,43), and both one-inequality failures, matched the stored results. |
| Paper | Three theorems, one lemma, three figures and three directly used references; 20 local-pair rows, four background rows and numerical claims passed the document checker. |
| PDF | 11 pages visually reviewed, all fonts embedded with Unicode mapping, five expected external links, no text outside page bounds, and no TeX warnings or overfull boxes. |
| Saved PDF | All 11 pages had identical extracted text and rendered pixels before and after delivery provenance metadata was added. The saved bytes are used in the ZIP. |

The retrieved v3.26 ZIP had SHA-256 `d63f118e659fd3a51c6d0f6ec60bf6c26a8b3be3df44a2b0defcf1949b6bb681`; all 45 entries of its manifest passed before its solver was used. The dependency is not repackaged in this release. The source code and data retain their original directory structure.

The final PDF is 219,234 bytes, SHA-256 `1a43c0ccf5f2842fc849574676a620517d040387ec586bf723cc97f1dd5722d2`. Detailed PDF checks are in `results/pdf_check.json`; input and unchanged-file identities are in `results/final_identity.json`.

## Commands and resources

The final directory and a fresh separate copy were each checked with:

```sh
python3 -B code/run.py --rebuild --solver /path/to/v326/code/distance.py --metrics /path/to/metrics.json
```

| Run | Elapsed seconds | Peak parent RSS, bytes | Peak child RSS, bytes |
| :--- | ---: | ---: | ---: |
| Final working directory | 13.013 | 90,144,768 | 103,407,616 |
| Fresh separate copy | 13.310 | 90,365,952 | 103,419,904 |

Linux, Python 3.12.16 and g++ 14.2.0 were used. Each verification process and its children inherited the 27,500,000,000-byte address-space ceiling. RSS columns are per-process maxima, not sums across simultaneous processes. Numerical verification uses no third-party Python packages. The two check logs are identical.

`results/final_rebuild.log` and `results/final_readback.log` contain these executions. Final sealing adds documentation, delivery PDF bytes and verification records, with no change to computation code, mathematical inputs, certificates or expected results. The sealed ZIP manifest covers every other member. `results/draft01/` retains the draft's original logs and PDF check as historical records; those values do not describe the final PDF.

## Review evidence and limits

The author supplied Claude review record 44, reporting no new findings. Its reported separately written checks and fault-injection results are summarized in `REVIEW.md`. The original review programs and record files were not supplied here. The remote L:, G: and Drive readbacks in that report were not performed again from this environment.

The report left the changed-background example, full certificate regeneration and classifier rerun outside some of its own executed checks. All three were executed during this finalization, as distinguished above. This remains drafting-side examination sharing finite inputs and theorems; **independent scientific verification is not claimed**.

The current session verified the eight inherited data identities and recomputed the complete six-row score array. It did not reacquire the final v3.29 ZIP/PDF or rerun that paper's entire global upper-certificate enumeration. The draft's source-archive identity check is retained as historical evidence in `results/draft01/provenance.log`, with expected identities in `data/origin.json`.

The 12,656 accepted formal aggregate tuples are not a count of all realizable multiplicity arrays or full histories. Union-graph walks may switch digits; only the 40 necessity walks are asserted to lie in the specified fixed system. The one-retained-nongraded-record scope, the distinction between maximum-attainment tests and arbitrary algorithms, and the open two-retained-record case are unchanged.

## PDF build environment

The installed TeX files were present but their format and search databases were incomplete. A local pdfLaTeX format and font map were prepared from the installed files, then the unchanged mathematical source was compiled. All fonts were embedded, and every page was rendered and inspected. The temporary build configuration is not part of the mathematical dependency chain; the normal TeX Live instructions in README.md remain applicable.
