# GST v3.111 | Preprint

Fourteen Moving Roots for Five Binary Forms of Degree Nine

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25476365

The English paper is `GST_v3.111_EN.pdf`. Its source is paper.tex. The Japanese proof in `PROOF_ja.md` contains the same 45 numbered and six unnumbered displays. `ZENODO.md` supplies the registration text. `REVIEW.md` describes record 126, the revisions and the scope of the checks. This is the final distribution of the v3.111 preprint.

## Main conclusions

Under (1) and transcendence degree one, Theorem 1 gives at least fourteen distinct moving split roots. All 51 vectors inherited from v3.110 at thirteen roots are excluded. Sections 2–7 account for 49. The file results/before_last.tsv is the intermediate pair after those sections. Section 8 excludes both members of that pair.

Section 9 removes nine of the 26 initial vectors at fourteen roots. The 17 words in results/remaining14.tsv represent ten reflection classes. Each quadratic has a moving root under the transcendence hypothesis, for every motion count. A double root must move. Existence and finiteness of the real set and the proposed general inequality in degree nine remain open.

Sections 10 and 11 require no transcendence assumption. The degree bound is 22,896. The bound 103,032 on the number of normalized labelled real realizations assumes finiteness.

## Reproduction

Extract into an empty directory. Run from that directory with assertions enabled. The reference environment used Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5, PyMuPDF 1.26.6 and MuPDF 1.26.11. The main contact and resultant programs use only the Python standard library. The audit uses SymPy. Use the listed renderer versions for exact text and pixel comparisons. No optimization software is required to check any certificate.

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py

Optional direct comparisons with the downloaded archive and with its predecessor are available.

    python -B code/manifest.py ../GST_v3.111_distribution.zip
    python -B code/replay.py ../GST_v3.110_distribution.zip

The manifest covers all other members. The previous archive digest and six inherited file digests appear in data/source_sha256.txt. After the first line its two paths give the current location and the v3.110 location. The replay runs one calculation at a time, sets the numerical libraries to one thread and compares six logs and six regenerated tables. Use -B to avoid unlisted bytecode files. On systems with RLIMIT_AS, code/limit.py enforces a per-process ceiling of 27,500,000,000 bytes or a lower inherited ceiling. On other systems use an equivalent external memory limit. The distribution needs far less memory than the ceiling.

## Certificate conventions

All word digits are strings in ABFHIJLNO order. A label followed by 1 or 2 names the corresponding stationary mark. In a contact, Q and P mean the linear forms with subscript plus. Sparse columns use mark.factor=value and omit zeros. Mark order follows ABFGHIJKLMNO, then the local index of the stationary root. Factor order follows the moving labels of ABFHIJLNO and then QZPSWV, retaining just the tracked contacts.

1. code/words.py reads the 48 signed orders, 212 insertions and 51 inherited words. code/contacts.py constructs the homogeneous systems and performs (12). At each step it minimizes the number of zero rays plus the number of opposite-sign pairs, breaking ties by the remaining equation order. Columns are then sorted lexicographically, beginning at index zero.
2. code/local.py uses A, D, S and B in that order. The graph is rebuilt once between the two passes and is updated in place within each pass. In `results/stages.tsv` the deletion counts include directly tested edges in both passes. The `lost` column counts visits to edges with a missing loop. Bulk clearance of incidences is separate. The three digests use compact ASCII JSON for the equation trace, ordered ray list and final support masks with adjacency masks.
3. data/certificates.json covers 25 representatives at thirteen and five at fourteen. H gives height weights and Z gives differences from the **last** tracked mark for each factor. D lists the scope, evaluation mark, target, set of term indices including the target and weight. In (23) remove the target index before taking the maximum. The unadjusted column of results/columns.tsv precedes these corrections. Only the word 011212222 uses D.
4. code/fan_check.py covers the last representative 111212221 separately. In data/cert123.json use the **first** tracked mark for each factor. R gives the ten weights of (29). The permutations under `order` break ties in choosing subdivisions. They act on the lexicographically sorted rays restricted to the indicated mark. For every violated target remove redundant indices in decreasing order of bound. Use the first minimizing choice of the sum over undominated branches of two plus the number of strictly positive rays in that branch. Every split is verified as it is applied. The output is results/final549.tsv.
5. code/audit.py reconstructs (18) with explicit rows and SymPy nullspaces. It also expands the final score into coefficients on contacts and recomputes the ten minimum terms from the sparse table.
6. code/first.py and code/second.py start with the same lifted.py equations. The first uses modular integer arithmetic and the second uses dense blocks, with exact small integer values in the matrix products. code/documents.py compares the two sources, registration data and PDF.

## Counts in the contact system

In `results/stages.tsv`, `coordinates` counts tracked mark–factor pairs. The sixteen endpoint relations in (9)–(10) supply three definitions for the scalar order and the two residual orders. This leaves thirteen rows. For each mark with k eligible rows in (11), subtract the first eligible row in the order of (8) from the next k − 1 rows. Substitute all definitions. The field `equations` counts every nonzero coefficient row at this stage. Repeated rows and linearly dependent rows each count. The field `peak` gives the largest number of stored rays before or during the equality cuts.

For `001222222`, the 44 attempted rows consist of 13 endpoint conditions and 31 differences. Nine vanish identically. The table records 35 nonzero rows, of which 30 are distinct. Their rank over the rationals is 21. The audit checks this example and all 30 recorded equation counts. The separate last representative appears in `results/fan_check.log`.

## Repeating the subdivision

The default replay uses the order in `data/cert123.json`. To vary only the starting order of the single-mark rays, run the following optional test.

    python -B code/fan_check.py --lex

The test uses the identity permutation at all three marks. Both runs verify the full sorted table `results/final549.tsv`. See `REVIEW.md` for the counts. Each reported cone count includes the starting cone and counts distinct nonzero cones by their sets of primitive rays. A terminal cone has no remaining ray that violates a tested span inequality. A cone for which every branch leaves only zero contributes no terminal rays.

The digest labelled `SHA-256 sorted columns` uses the complete coordinate tuples in lexicographic order, with zero entries restored. Serialize the list as compact ASCII JSON using `separators=(',', ':')`, without a trailing newline. The score and index are excluded. The audit also reconstructs this digest from the sparse table.

## Rebuilding the paper

Use pdfLaTeX with the packages named in paper.tex. To compare the original typesetting bytes, use the TeX versions in results/tex_build_A.log. Choose a fresh directory outside this tree.

    python -B code/rebuild.py ../fresh111
    python -B code/pdf_check.py ../fresh111

The two clean builds use fixed time settings and agree byte for byte. The uploaded and retrieved PDF has a different internal encoding. Its text and RGB renderings at 100 dpi agree with the original on every page. The retrieved PDF is the file included here. Both the original and distribution digests appear in results/pdf_check.json.
