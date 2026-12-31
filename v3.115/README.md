# Generative Structural Theory v3.115

**Sixteen Moving Roots for Five Binary Forms of Degree Nine**  
Koji Okino · SD Lab LLC · Final preprint · 22 December 2026  
DOI 10.5281/zenodo.25476455

## Results

Theorem 1 assumes (1) and transcendence degree one of the normalized coefficient field. It eliminates the four movement vectors in two reflection classes remaining at fifteen moving roots in v3.114. The unique possible movement vector is 112222222. At most forty signed orders remain. The paper makes no claim that any of them occurs.

Theorem 3 assumes (1) and allows any transcendence degree. It counts one boundary plane with transverse length twelve after the first general cubic. The degree bound becomes 16,164. The bound 72,738 for the normalized labelled real set requires finiteness.

## Contents

- GST_v3.115_EN.pdf is the 26-page English manuscript. The source paper.tex and the Japanese proof PROOF_ja.md share all 56 numbered displays in eight sections.
- ZENODO.md contains registration metadata. REVIEW.md summarizes record 130, documents the changes for release and distinguishes the review from the checks supplied here.
- data/source_sha256.txt gives the v3.114 distribution digest and the six inherited modules. SHA256SUMS.txt covers every archive member other than itself.
- results/assignments.tsv lists every tuple before the joint feasibility test. The other files in results contain arithmetic and build records.

## Reproduction

Run in the extracted directory using an unoptimized Python interpreter. The reference versions are Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Use a computation ceiling of 27,500,000,000 bytes. The scripts respect a lower existing address-space limit and apply the ceiling on systems with RLIMIT_AS. Where unavailable, set the limit externally. Run the jobs in sequence.

~~~sh
python -B code/manifest.py ../GST_v3.115_distribution.zip
python -B code/replay.py
python -B code/pdf_check.py
python -B code/controls115.py
~~~

The argument of manifest.py is optional. It adds an exact comparison against every ZIP member. To check inherited files against the original archive, supply the directory containing GST_v3.114_distribution.zip as the sole argument to replay.py. The default checks the six local digests. All new calculations are offline.

| Program | Purpose |
|---|---|
| cases115.py | Run both enumerations and write assignments.tsv in the current working directory. Use replay.py to do this in a temporary directory and compare all rows. |
| Nstationary.py | Extend each flag to a maximal one for the local cuts and select the corresponding face. Join G, M, K, N, then cut a joint cone. |
| Astationary.py | Eliminate the A coordinates. Compute supports separately for each nonempty flag. Combine G, K, M and check the projected cone. |
| audit115.py | Recompute rational ranks on the recorded tuples from the eleven displayed rows. Check the simple contacts and top layer in the 42 rescaling cases. |
| derivative115.py | Reconstruct (26), check the two row relations and verify all 153 derivative decisions using the support at G. |
| scale115.py | Verify ten normalization coefficients, the residue equations and the unit ideal. |
| plane115.py | Check the plane, tangent and minor over free X,Y, then the sample initial forms, two sextic values and the bounds. |
| documents.py | Check the shared displays, section count, fixed metadata and five references. |
| controls115.py | Test 17 altered copies and rerun the five checks on restored inputs. |
| replay.py | Regenerate the assignments and compare six standard logs. Negative controls and PDF checks have separate commands. |

The six modules inherited unchanged from v3.114 are contacts.py, local.py, limit.py, manifest.py, boundary113.py and degree112.py. The two PDF programs are described below. Use the stated PyMuPDF and MuPDF versions when comparing page digests.

## Reading the table

The first column gives the stationary owner. Row indices start at one. Commas separate indices of a lower flat and a slash separates successive flats. A dash denotes the empty flag or the absence of recorded multiplicity. For the owner A, the column N is unused. The columns G, M, K, N always appear in that order. Their entries list labels with nonzero multiplicity, with a suffix 2 for multiplicity two. They include untracked residuals and omit the fixed copy of each owner. The N label in the N case refers to its moving part.

The column rays counts primitive joint rays for a feasible support. The value zero denotes an infeasible support under (22), including a cone supported only on a smaller face. The decisions scale and zoom both apply Lemma 2. The derivative decisions start with D and identify the target. Each decision is the first applicable test in the order of Section 6. The tuples describe local data. The 104 joint supports in the N case and the 104 pairs of a movement vector and a signed cyclic order in (4) count different objects.

For derivative decisions, the restriction removes tracked part coordinates whose contact at G is zero. Both row coordinates in (26) remain available. In 68 of the 153 decisions the target vanishes on this restricted space. Of those 68, exactly 28 have no remaining coordinate with a strictly smaller bound. See results/derivative115.log and REVIEW.md for the breakdown.

## Rebuilding the PDF

Use pdfLaTeX with the packages in paper.tex. The two recorded builds use TeX Live 2025/dev/Debian with pdfTeX 1.40.26. The target must be a new directory.

~~~sh
python -B code/rebuild.py ../build115
python -B code/pdf_check.py ../build115
~~~

Each build uses two passes. The recorded builds agree byte for byte. The distributed PDF was read back after storage and its internal representation differs. The PDF checker compares text and 100 dpi RGB pixels for every page. The exact digests depend on the typesetting and rendering environment. The archive contains only the distributed English PDF.
