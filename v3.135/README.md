# GST v3.135 · Preprint

Koji Okino · SD Lab LLC · 2026-12-25  
DOI 10.5281/zenodo.25560200

The English paper is GST_v3.135_EN.pdf. Its source is
paper.tex. PROOF_ja.md gives the Japanese proof with the same 62 numbered
displays. The paper has 20 pages, five sections, three theorems, one
proposition and three references. ZENODO.md contains the bibliographic
record. REVIEW.md summarizes the steps to examine in each proof.

With one double root the 35 candidates reduce to 24 in at most 18
reflection classes. On the constant branch with scale length three,
either endpoint ratio alone gives at most 56 directions. The unrestricted
direction bound on this branch is 502. Existence remains open.

## Verification

Extract into a clean directory. Run from the directory containing this file.
The checks require assertions. Use Python without -O or -OO and with -B
to keep bytecode files outside the manifest.

    python -B code/manifest.py ../GST_v3.135_distribution.zip
    python -B code/replay.py --full

The first command verifies 42 digests and compares all 43 ZIP members.
Omit its path argument to check only the extracted files.
The ZIP, optional previous distributions and all new TeX build directories
belong outside the extraction. The recorded environment used 64-bit
CPython 3.12.16, python-flint 0.9.0, SymPy 1.14.0 and PyMuPDF 1.26.6
with MuPDF 1.26.11. On platforms supporting RLIMIT_AS, code/limit.py
caps each process at 27,500,000,000 bytes or any smaller current limit.
Run the programs sequentially and respect the aggregate limit of
27,500,000,000 bytes. The replay runs one program at a time.

The default replay compares seven program outputs with results/*.log.
The --supplement option selects three more checks. The --full option
runs both groups. The programs require no network or search solver.

| Program in code/ | Scope |
| --- | --- |
| cubic135.py | Generate the tests (2)–(14) and verify eleven identities using sparse integer polynomials. |
| orders135.py | Check the input digest, the two tables, reflection pairs and detection of altered weights by both implementations. |
| endpoint135.py | Check the H chart, the forced root intervals, contrast identities and cancellations in (17)–(23). The order and inequality arguments are in the paper. |
| one135.py | Form the 14 rows, interpolate on the full integer grid, divide, verify coefficient gcds, symmetric conversion and irreducibility at product 97. |
| escape135.py | Check supports, heights, boundary equations, univariate eliminations, Jacobians, nonzero factors and the extra 88 units. |
| documents.py | Check all numbered displays against the Japanese proof and check metadata, references and section structure. |
| pdf_check.py | Check the supplied PDF, per-page text and pixels and the two build records. |
| dense135.py | Generate all tests independently by reversed products, compare rows, and check all 5,236 entries of the eleven dense residual vectors. |
| probe135.py | Evaluate the determinant directly in characteristic 1,000,003, check four residues and use 61 nodes plus six validation nodes at product 97. Verify irreducibility by Frobenius. |
| local135.py | Compute the four boundary algebras over the rationals by Gröbner bases. Check their dimensions, a simple spectrum and the norms of the last factor. |

## Three optional checks

Run each command from the extracted root. Compare the standard output
with the file of the same name ending in .log under audit/. Progress on
standard error is excluded from that comparison. These checks run
separately from the ten programs selected by --full.

    python -B audit/weights135.py
    python -B audit/bareiss135.py
    python -B audit/volume135.py

| Program | Scope |
| --- | --- |
| weights135.py | Increase each of the 5,224 nonzero weights by one in turn. Resum each altered identity in the sparse basis and compare it with a dense integer matrix product. |
| bareiss135.py | Use the same 14 rows as one135.py. Specialize t from −160 through −2 and compute all 159 determinants over Z[w] by fraction-free elimination. Compare with the interpolant. |
| volume135.py | Reconstruct the supports and triangulate 31 five-dimensional and 15 four-dimensional Minkowski sums incrementally. Recover the mixed volumes 860 and 98 without a supplied list of facet normals. |

The first two programs reuse the row generators in code/. The third
constructs the supports directly from the five equations. The count of
98 also requires the projection and deformation arguments of [1] and [2].

## Data and conventions

data/orders134.json is the unchanged list from v3.134. Its triples are
[representative, signed word, doubled letter]. data/orders135.json contains
the 24 survivors in the original order. A missing quadratic letter denotes
a nonreal conjugate pair. Survivors have not been shown to be realizable.

Each row in data/cubic135.json consists of a triple followed by an empty
reserved list and a list of [index, integer weight] pairs. Indices start
at zero in the concatenation of strict tests and equations. Missing entries
have weight zero. The pole is the unique occurrence of the doubled letter.
A sign change at the seam is implemented by the case swap.

In cubic135.py the first block of variables lists the nonzero finite marks
from left to right, the hidden sums in FHIJLNO order and the common S.
The next weight consists of the hidden products in the same order and the
four U coefficients. The last weight consists of the four V coefficients.
The code uses |b| times the monic elementary sums. It omits vacuous rows,
keeps the first copy of a duplicate and takes products in generation order.
The displayed sign tests use positive content normalization. The function
build gives the definitive indexing. No floating-point result is needed
to validate a weight or a polynomial identity.

The grid interpolation in one135.py uses factorial-scaled integer Lagrange
matrices and exact division. The calculation at the prime in probe135.py
checks the specialization separately. The proof of scheme length uses
the power filtration, including nilpotents. Its subject is the necessary
scheme, distinct from the original scale fibers of length three.

## Prior results and reproducibility

The input words, the fixed-pair length theorem and the earlier count of 270
are taken from GST v3.134. The two mixed volumes from GST v3.130 are
recomputed in audit/volume135.py. The other cited theorems remain inputs.
For an optional source comparison put the two cited ZIPs,
named GST_v3.130_distribution.zip and GST_v3.134_distribution.zip, in
one directory and supply its path to the following command.

    python -B code/documents.py ../prior

This checks both ZIP hashes, every internal digest, the bibliography,
the inherited candidate list and twelve inherited displays.
The original paper was compiled with pdfTeX 1.40.26. Use a new directory
for each invocation of the build command.

    python -B code/rebuild.py ../fresh
    python -B code/pdf_check.py ../fresh

The build program runs two clean two-pass builds with SOURCE_DATE_EPOCH
1798156800 and UTC. The PDF distributed here contains added file metadata.
The two fresh raw outputs must agree byte for byte with each other and with
the recorded raw TeX output. The distributed file has its own digest.
Text and RGB pixels at 100 and 200 dpi must match on every page.
If matching only the visual output on a different TeX installation,
use the following command and report the binary comparison separately.

    python -B code/pdf_check.py --visual ../fresh

A different rendering library may itself change the pixel or text digests.
These calculations support the proofs. They do not certify external review.
