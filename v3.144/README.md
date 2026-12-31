# Generative Structural Theory v3.144

**Excluding the Quadric Case for Five Real Binary Forms of Degree Nine**

Preprint · Koji Okino · SD Lab LLC · 25 December 2026  
DOI 10.5281/zenodo.25603243

GST_v3.144_EN.pdf is the English paper. Its source is paper.tex.
PROOF_ja.md gives the Japanese proof. ZENODO.md contains the registration text.
Theorem 1 assumes degree 18 and no real projective root of D. It removes the zero
scalar branch only. Section 5 concerns the separate normalized complex scheme.
Section 6 allows real roots and counts ordered choices of a candidate and a center.

## Replay

Extract into a clean directory. Run from its root, with assertions enabled.
Tested with CPython 3.12, python-flint 0.9.0 and PyMuPDF 1.26.6 (MuPDF 1.26.11).
Only the PDF test requires PyMuPDF. All arithmetic checks are local.

~~~text
python -B code/manifest.py ../GST_v3.144_distribution.zip
python -B code/replay.py --full
~~~

The optional argument to manifest.py is the location of the ZIP. Without it
the script checks the extracted files only. Do not create build or log files in
the extracted tree before checking its inventory. The replay compares full logs
with line endings normalized. Use --serial to run one script at a time.
The archive contains the eight default checks and two additional checks selected with
--supplement or included with --full. The helper limit.py sets the address-space
ceiling to at most 27,500,000,000 bytes per process on platforms with RLIMIT_AS.
For a shared machine-wide ceiling use the serial option and an OS job limit.

## Arithmetic and proof map

| Script under code/ | Formula range | Recomputed evidence |
| --- | --- | --- |
| witness.py | (3)–(6) | Exact coefficients in the basis 1, sqrt(5) and the 18 strict signs in witness.json |
| net.py | (5), (12)–(15) | Interpolation rank, coprimality, witness discriminant, the (4,4) kernel and pencil |
| curve.py | (17)–(22) | Simple-root rows, rank, normalized residual, five resultants, slices, initial forms |
| centers.py | (21)–(25) | Exact products and transverse intersections with the graphs |
| low144.py | (28)–(36) | Integer elimination for the two exceptional length-two conditions |
| projection144.py | (38)–(42) | All 975 projections from the 964 words of v3.143 |
| documents.py | (1)–(42) | Metadata, references, paired displays, selected tables and log counts |
| pdf_check.py | All pages | PDF metadata, links, logs, text and raster digests, replay line |
| slices.py | After (19) | Second interpolation on 440 new parameters with t fixed |
| newton144.py | (31)–(36) | Endpoint recurrence, integer specializations and Newton interpolation |

The two checks of (35) use different calculations. The first takes multivariate
resultants directly. The second represents each linear remainder by its values
at 0 and 1 and constructs the minors by a two-row Laplace expansion. For
bidegrees (a,b) and (c,d) in u,v, the degree of the resultant in u is at most
ad + bc by the row counts of the Sylvester matrix. Here the bounds are 684
and 648. The second check specializes u to consecutive integers starting at 4,
checks both v-degrees at every step, and interpolates from 685 and 649 values.
One further evaluation per polynomial checks the reconstruction. Both methods
verify the full primitive gcd, including every exponent.

In data/residual.json the rows called points have entries a, b, u, v in (18).
The coefficients are in the listed order, with u^21 coefficient one.
The two variables in the polynomial context in net.py are reused for u,v after
interpolation. The order of the nine marks is that of (3). The residual is
reconstructed over the residue field. Integrality after primitive scaling,
lifting, and the degree bound are proved in the paper. The code does not
expand the universal discriminant. The second interpolation uses the same
basis, a different construction of the points and a disjoint parameter set.

In data/profiles143.txt, the first five digits denote singleton weights.
The remaining ten digits are pair weights in lexicographic order. Each line
is one representative up to relabelling. A projection count includes each
center of weight three once for that representative. These data set necessary
conditions and assert no realizations.

## Optional checks with previous releases

Place GST_v3.N_distribution.zip for N = 121, 139, 141, 142 and 143 in a
separate directory, for example ../priors. Use the final distribution archives.

~~~text
python -B code/priors144.py ../priors
~~~

Compare the printed output with results/priors144.log. The script checks
archive hashes, internal manifests, metadata, bilingual displays, inherited files
and the locations of specific inputs. It does not reprove the earlier theorems.

## Optional typesetting

The two archived TeX logs come from pdfTeX 1.40.26 with the format and
packages shown there. Use a new directory outside the archive.

~~~text
python -B code/rebuild.py ../build144
python -B code/pdf_check.py ../build144
~~~

Each build runs two passes. Strict mode checks both new builds against the
recorded TeX output byte for byte. The distributed PDF has additional metadata
from storage. The record compares text and RGB samples at 100 and 200 dpi for
every page. With a different TeX setup, the following command permits a
difference from the recorded TeX bytes while retaining the text, pixel and
within-run comparisons.

~~~text
python -B code/pdf_check.py --visual ../build144
~~~

Successful numerical checks do not by themselves certify the arguments about
discriminants, deformation, local multiplicity or orientation. These steps are
given in the English paper and the parallel Japanese proof.
