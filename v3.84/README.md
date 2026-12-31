# Generative Structural Theory v3.84

A Uniform Degree Bound for Five Binary Forms  
Koji Okino · SD Lab LLC · 19 December 2026  
DOI 10.5281/zenodo.25327224

Preprint, final distribution for v3.84. Theorem 1 gives
61v < 142n, with v the degree of the gcd of the ten triple Vandermonde
products. The hypotheses and notation are on page 1. Section 12 gives an
explicit family attaining v = 2n for even n. The optimal coefficient is open.

## Contents

- GST_v3.84_EN.pdf is the English manuscript.
- paper.tex is the source. PROOF_ja.md gives the Japanese proof with the same 44 numbered equations.
- ZENODO.md contains the deposit fields. REVIEW.md lists the revisions and proof checks.
- code/ contains the checks and build tools. results/ contains their logs and page digests.
- SHA256SUMS.txt covers every other file in this archive.

## Verification

The recorded environment used 64-bit Linux with Python 3.12.16, SymPy 1.14.0,
PyMuPDF 1.26.6 and MuPDF 1.26.11. The typesetting runs used pdfTeX 1.40.26
(TeX Live 2025/dev/Debian) with the packages named in paper.tex.
Use a compatible POSIX environment with resource.RLIMIT_AS. The scripts apply
a per-process address-space ceiling of 27,500,000,000 bytes or any stricter
existing limit. They run the checks sequentially. Keep assertions enabled.

From the extracted folder, run

    sha256sum -c SHA256SUMS.txt
    python3 -B code/verify84.py

For an archive and standalone PDF in the parent directory, run

    python3 -B code/verify84.py --archive ../GST_v3.84_distribution.zip --standalone ../GST_v3.84_EN.pdf

Add --rebuild to run two clean two-pass builds in a temporary directory.
To retain the outputs, use a new directory and run

    python3 -B code/rebuild.py ../build84
    python3 -B code/pdf_check.py ../build84

The two original builds were byte-identical. Library storage changed the PDF
byte stream. The standalone and enclosed PDF files use the same retrieved
bytes. The build comparison checks extracted text and RGB pixels at 100 dpi
on each page. The recorded digests, version strings and rendering comparisons
are environment-sensitive. The archived TeX logs record the original runs.
The --record modes are for preparing the distribution.

## Scope of the checks

- structure84.py checks split counts, the centered quartic, Hermite interpolation, the cubic transformation, residue formulas and degree arithmetic.
- conic84.py checks the two symmetric forms, the conic, exceptional parameters and the radius-45 estimate.
- moments84.py checks the normalized equations, the four determinants and the radius-14 estimates.
- examples84.py checks 27 examples in homogeneous coordinates and the even-degree family symbolically. Three further tests in degrees 61, 122 and 183 compute the affine gcd and the order at infinity separately.
- doc84.py compares numbered displays after normalizing notation and checks metadata, the reference, PDF links, bookmarks and embedded fonts.
- verify84.py checks the manifest, replays these five logs, checks all four columns of the table, locates the first integer improvement at n = 61 and validates the PDF record. Extra arguments allow comparison with the original archive and standalone PDF.

The checks cover selected identities, calculations and examples. The global arguments
about orders, ramification and the residue sum require reading the proof. The
examples do not determine the optimal coefficient or test all families near
the upper bound. The preprint makes no claim of literature priority.
