# Generative Structural Theory v3.85

A Differential Bound and the Twice-Degree Threshold for Five Binary Forms  
Koji Okino · SD Lab LLC · 19 December 2026  
DOI 10.5281/zenodo.25327483

Preprint, final distribution for v3.85. In the setting on page 1, Theorem 1 gives
58v ≤ 135n − 32. Sections 1–11 give the uniform bound. Section 12 proves
v ≤ 2n for n ≤ 6 and for planar images. Sections 13–14 extend the latter
conclusion to quadrics and give a rank condition on any example with v > 2n.
The existence of such an example remains open.

## Contents

- GST_v3.85_EN.pdf is the English manuscript, 15 pages.
- paper.tex is its source. PROOF_ja.md is the Japanese proof. The two texts share 14 numbered sections and 53 numbered displays.
- ZENODO.md contains the deposit fields. REVIEW.md records the revisions, the integer bounds and 14 proof checks.
- code/ contains the verification and build programs. results/ contains the recorded outputs.
- SHA256SUMS.txt covers the other 23 files in the archive.

The only direct reference is GST v3.84, DOI 10.5281/zenodo.25327224.
The manuscript cites its local calculations by equation or section.
Consult that version when checking the hypotheses used here.

## Reproduction

The recorded runs used 64-bit Linux, Python 3.12.16, SymPy 1.14.0,
PyMuPDF 1.26.6, MuPDF 1.26.11 and pdfTeX 1.40.26
(TeX Live 2025/dev/Debian) with the packages listed in paper.tex.
The programs require POSIX resource.RLIMIT_AS. They apply a per-process
address-space limit of 27,500,000,000 bytes or any lower existing limit.
Run sequentially with Python assertions enabled.

From the extracted directory run

    sha256sum -c SHA256SUMS.txt
    python3 -B code/verify85.py

With the archive and the standalone PDF in the parent directory, the complete test is

    python3 -B code/verify85.py --archive ../GST_v3.85_distribution.zip --standalone ../GST_v3.85_EN.pdf --rebuild

Omit --rebuild to skip the two new pdfLaTeX runs. To keep both two-pass
builds, choose a directory that does not yet exist and run

    python3 -B code/rebuild.py ../build85
    python3 -B code/pdf_check.py ../build85

The initial two builds yielded identical bytes. Library storage changed the PDF
byte stream. Both copies of the distributed PDF use the bytes retrieved from
storage. The comparison with the typeset original covers extracted text and
100 dpi RGB pixels on every page. See results/pdf_check.json for separate
digests. In the two archived logs the temporary path to the local TeX tree
is shown as TEXMFVAR. Replay checks depend on the recorded versions, rendering engine
and TeX installation. The --record modes are for preparing the archive.

## Scope of the checks

- local85.py evaluates the cubic terms at the two low excess orders, the singleton residue polynomial, the three-value cases and the sum in (19).
- ode85.py checks homogeneity, the radial identity, the corrected derivative, the full cancellation of the radical and the factor R cubed. It checks (41) by reduction modulo two quadratics and by eliminating the root variable.
- cover85.py enumerates the planes and rank-nine closures using integer elimination. It counts all independent nine-point sets and the distinct closures by size. It tests the covers, the remaining permutation orbit, the representative quadric and its tangent plane.
- degrees85.py verifies the degree arithmetic, the degree-six obstruction and the even-degree family. It exhausts the 293,930 weight vectors of the remaining sextic case. It computes 37 selected rational examples through degree 300, counting the order at infinity separately. Its printed upper bounds through degree 3000 are arithmetic comparisons.
- doc85.py compares numbered displays after normalizing notation and prose. It checks the deposit fields, identifiers, reference, PDF metadata, link targets, bookmarks and font embedding.
- verify85.py checks the manifest, replays the five outputs, checks the bilingual table, the 12 integer comparisons and the rational differences, and validates the PDF record. Its optional arguments test the archive, separate PDF and fresh builds.

The proof of the assertion on quadrics uses the finite classification.
The sextic enumeration is an additional check of the direct argument in
Section 12. The examples are a selected sample. The symbolic checks alone cannot settle
the local and global arguments or determine the best possible coefficient.
The preprint makes no claim of priority.
