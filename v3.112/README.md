# Generative Structural Theory v3.112

**Simple Split Roots for Five Binary Forms of Degree Nine**  
Koji Okino · SD Lab LLC · Preprint · 22 December 2026  
DOI 10.5281/zenodo.25476397

## Results and scope

Under (1) and the transcendence degree one hypothesis, all nineteen split roots are simple. If exactly fourteen move, the only candidate vector is 112222211 in the order ABFHIJLNO. The normalized finite real order is AOOGKNNB. The existence of such a realization and the exclusion of this last candidate remain open.

Sections 8–10 require no transcendence hypothesis. They give the degree bound 16,848. The upper bound 75,816 on the size of the entire normalized labelled real set assumes that this set is finite. See Theorem 2 for the fiber bounds.

## Contents

- GST_v3.112_EN.pdf and paper.tex contain the English paper and source. PROOF_ja.md contains the Japanese proof. The texts have ten sections, 66 numbered displays and nine unnumbered displays.
- REVIEW.md explains the correction to (50), the checks on the exceptional case in Section 7 and the scope of the review. ZENODO.md contains the registration metadata.
- data/remaining14.tsv has the 17 incoming vectors. results/remaining14.tsv has the single surviving candidate. Read the words as strings to preserve leading zeros. The motion column lists the nine counts in ABFHIJLNO order. The full column lists exactly the labels with two distinct moving roots. The epsilon flag is one for a moving square on F. The representative is the lexicographically smaller of the word and its reflection.
- data/source_sha256.txt identifies the two input archives and seven inherited files. In each row, the digest and destination precede the source archive and original path. A dash in the destination field denotes an archive digest.
- data/square.json follows the 212 rows of data/f_assignments.tsv. A null entry marks a first-stage survivor. The sixteen certificates in data/square_end.json follow lexicographic order on four signs in {-1,1} in the polynomial order of (38).
- results/columns.tsv stores the five graphs of Section 2. A column index starts at zero within its word. The two graphs in Section 7 are regenerated in memory.
- SHA256SUMS.txt covers every other member of the archive.

## Run the checks

Use the extracted directory as the working directory. Keep new output and the ZIP itself outside it. The recorded environment used Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Use matching versions to reproduce log text and PDF diagnostics. No optimizer is needed. Run without Python optimization. The address-space ceiling is 27,500,000,000 bytes where RLIMIT_AS is available. Maintain the same cap on other systems.

    python -B code/manifest.py
    python -B code/replay.py
    python -B code/pdf_check.py

The manifest accepts the ZIP path as an optional argument. The replay accepts an optional directory containing GST_v3.111_distribution.zip and GST_v3.104_distribution.zip. With that argument it verifies both archive digests and compares each of the seven inherited files with the source member. Otherwise it uses the seven digests in the record.

The replay compares eleven logs and three regenerated tables. It includes the tests of (50) in code/boundary.py. This program reconstructs the restricted polynomials from the model, checks the rational family and calculates the projective dimension of a closed set containing the locus in question. It also checks the two nonvanishing arguments used in the paper.

## Additional checks

Run each command separately and compare its output with the corresponding log in results/.

    python -B code/alternative.py
    python -B code/packed.py
    python -B code/regression.py

The first command checks the alternative presentation of the exceptional ideal of Section 7. The second uses packed integer elimination on the homogeneous slices of Section 9. It shares the defining polynomials with degree112.py. The third works on temporary copies and tests four unchanged inputs and eight deliberately altered ones. It is specific to this release.

## Build the English PDF

Use pdfLaTeX with the packages listed in paper.tex and scalable fonts including Palatino, Helvetica and Courier. The recorded engine was pdfTeX 1.40.26. Choose an unused directory outside the extracted tree.

    python -B code/rebuild.py ../build112
    python -B code/pdf_check.py ../build112

Each clean build uses two passes. The builds agree byte for byte. The distributed PDF is the copy retrieved after storage. Its byte serialization differs from the typeset file. The check compares the extracted text and rendered RGB pixels at 100 dpi on all 36 pages. It also verifies the TeX source digest, the build logs and the two PDF digests in results/pdf_check.json.
