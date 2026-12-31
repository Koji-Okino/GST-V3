# GST v3.116 · Final distribution

**Common Pole Sets and Height Bounds for Five Binary Forms of Degree Nine**  
Koji Okino · SD Lab LLC · 2026-12-23 · DOI 10.5281/zenodo.25492388

Read GST_v3.116_EN.pdf for the English paper. PROOF_ja.md gives the Japanese proof with the same 63 numbered displays. The source is paper.tex. ZENODO.md contains the catalogue entry. REVIEW.md documents the scope of verification and the changes since research draft 01.

## Results and assumptions

Theorems 1 and 2 assume transcendence degree one for the normalized coefficient field. They give a common pole for five quadratics and twelve strict height inequalities. Theorem 3 only needs the original degree and gcd assumptions. Four planes lower the degree bound to 16,152.

The 1,161 surviving assignments satisfy necessary local tests. The strictly positive weights solve a linear relaxation. Existence, finiteness and exclusion of sixteen moving roots remain open. The supplemental five-pole index is separate from the proofs.

## Reproduce the computation

Start from a clean extraction. Run commands sequentially from the directory containing paper.tex. Use Python without optimization. The -B option keeps cache files out of the directory checked by the manifest. No network access or earlier archive is required.

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py
    python -B code/controls116.py

The optional argument to manifest.py is the ZIP pathname. This also compares the complete list of entries, their CRCs and their bytes with the extraction. An optional directory argument to replay.py checks the SHA-256 of GST_v3.115_distribution.zip and compares seven inherited files with that archive. Without it the program checks the seven recorded file digests.

Replay compares eleven logs. It regenerates assignments.tsv, rays.tsv and cones.tsv in a temporary directory and checks their bytes. It separately regenerates common116.tsv in memory. Enumeration and the second join may each take a few minutes. The controls use temporary copies to test fifteen mutations and rerun nine restored checks.

Tested with CPython 3.12.16, SymPy 1.14.0, NumPy 2.3.5, PyMuPDF 1.26.6 and pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). Integer and rational arithmetic suffice apart from the exact quadratic extension in the boundary computation. The computation ceiling is 27,500,000,000 bytes. The limit module applies an address-space limit where RLIMIT_AS is available. Use an equivalent job limit elsewhere. The release tests used a lower shell limit.

## Rebuild the paper

Install the TeX packages in the preamble with the Palatino, Helvetica and Courier fonts. Choose a new path outside the extraction.

    python -B code/rebuild.py ../build116
    python -B code/pdf_check.py ../build116

The first command makes two clean two-pass builds with a fixed epoch. The second checks the logs, native output, metadata, links, page headers, dates and equation numbers. It compares extracted text and RGB rendering at 100 dpi with the distributed PDF on every page. The stored PDF was read back before packaging. Its internal representation differs from the native builds. See results/pdf_check.json for both digests and the per-page checks. A different TeX or rendering installation can change binary or pixel digests.

## Tables in results

Row IDs start at one after the header. A dash represents an empty entry.

| File | Rows | Contents |
| --- | ---: | --- |
| assignments.tsv | 4,588 | Flag, multiplicities at G, K, M, usable ray count and first applicable decision |
| rays.tsv | 431 | Primitive rays of the retained cones in numerical lexicographic order, with 41 contact columns |
| cones.tsv | 1,161 | Retained assignments and the ray IDs in each joint cone |
| common116.tsv | 154 | Supplemental selection with F, H, J, N and O in the split support at M |

In a flag, slashes separate consecutive proper flats. Commas separate one-based projection row numbers within a flat. At each mark a trailing 2 gives the preceding label multiplicity two. Include untracked residuals and omit the fixed mark. The gaps are recovered from (14). Distinct assignments can have identical cones.

The rays column of assignments.tsv is zero when the tracked data are zero or when joint positivity fails. In the latter case the raw cone may have rays on a proper face. In the plane test, order the layers first, then the alphabetical strings naming the planes, then the marks G, K, M. A derivative or coefficient code records one contradicting target in the first applicable test.

In common116.tsv, cone_id and mirror_id refer to data rows of cones.tsv. Class numbers follow increasing smaller cone ID in each reflection orbit. The orbit size counts assignments. The ray IDs refer to the full rays.tsv. This table indexes local candidates only.

## Verification programs

* core.py enumerates the flags, one-mark supports, multiplicities and degree-compatible triples. cases116.py tests the joint cones, checks reflection, verifies the ray hypotheses in Section 5 and writes the three main TSVs. Run the latter on its own only in an empty working directory.
* tests116.py applies plane, derivative and rescaling tests. coeff116.py uses uppercase quadratic labels for slopes and lowercase ones for constant terms in its coordinate basis. heights116.py contains the twelve lists of integers in (44).
* join116.py repeats the join by capacity vectors using the same one-mark lists. Supply the path to assignments.tsv. audit116.py rebuilds projection ranks and checks layer thresholds, the retained incidence data and all twelve strictness witnesses.
* joint116.py constructs the joint equations directly and compares the resulting primitive rays with core.py. section4_check.py uses the second construction and separate implementations of the Section 4 tests to check every recorded decision through (26).
* algebra116.py checks the saturated unit ideal, the ordinary-order gaps and the leading ratios for six poles. Section 5 derives the reductions. balance116.py reproduces (46)–(47) in rational arithmetic.
* residual116.py checks the plane identities with free X,Y, the restrictions and the four cubic leading coefficients. weight116.py checks the closure chart, simple cuts and generic weight two on both quadrics.
* common116.py verifies the supplemental index. The optional --table flag writes the regenerated TSV to standard output.
* documents.py checks both manuscripts, all numbered displays, catalogue metadata and the two references. SHA256SUMS.txt covers all other files in the distribution.

The seven unchanged modules are listed in data/source_sha256.txt. In particular, contacts.py and local.py provide the endpoint system and ray operations for the first construction. Its derivative routine doubles all bounds uniformly. The degree modules supply polynomial definitions. Their earlier standalone bounds are superseded by the calculation in Section 8.
