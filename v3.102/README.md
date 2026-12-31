# Generative Structural Theory v3.102

**Octic Rows and Deformation Obstructions for Five Binary Forms of Degree Nine**

Preprint · 21 December 2026  
Koji Okino, SD Lab LLC  
ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25450124

## Scope

The model parametrizes normalized labelled real candidates with Vandermonde gcd degree above 18 in degree nine. The paper proves four theorems and a corollary. It leaves existence of a realization, finiteness of the whole real set and the degree-nine twice-degree bound open. The candidate counts do not count solutions.

| Question | Result | Equations |
|---|---|---|
| Can a tangent extend? | A 38 by 36 split matrix gives the dual tests at every order. With rank 15 and a nonzero sextic, one remainder of degree at most 14 characterizes the second lift. | (7)–(19) |
| Which doubles can persist? | At transcendence degree one, only F and at most one of H, J, N, O may have double roots. | (20)–(31) |
| How large are the fibers? | At most 4,665,600 over a value of g or q and 933,120 over a value at infinity. | (32)–(41) |
| What Taylor order suffices? | Test through 2,799,360 inclusive at a point of original Jacobian rank 15. | (42)–(43) |
| How many points if the whole real set is finite? | At most 6,765,120. Every finite fiber of the integer projection obeys this bound too. | (44)–(49) |
| How many integer bases can have infinite fibers? | At most 3,732,480. At least one base from 0 through 3,732,480 works. | (49)–(50) |
| Which points are unconditionally limited in number? | At most 9,331,200 have a double I or L or at least two doubles among H,J,N,O. | (51) |
| How many words remain? | 48 in 14 classes, for the same profile. | (52)–(57) |

## Reading order

The English PDF and paper.tex give the 24-page manuscript. PROOF_ja.md is its Japanese counterpart with the same 59 numbered displays. ZENODO.md is the registration text. REVIEW.md lists the changes and 18 checks for this release. TREE_GUIDE.md documents the certificate format, leaf numbering and placement counts. All remaining files are inputs, computation and build records, programs or checksums.

The final GST_v3.101_distribution.zip used here has SHA-256 02ba038a9ab3c2809cdbbc541ca9bbddb331c6b7620ad9e2f19b217497116ce6. Its results/candidates.txt and results/survivors.txt are copied under data/ and their digests are checked by order_tables.py. The code files model.py, residual.py, second.py and limit.py are unchanged from that distribution. The seven data/tree_NN.json files are new. NN is a one-based input row. Word positions are zero-based.

## Reproduction

Extract without changing line endings. There is no enclosing directory. Run these commands from the extraction root with assertions enabled. Use a fresh build directory.

~~~sh
sha256sum -c SHA256SUMS.txt
python3 -B code/run.py
python3 -B code/documents.py
python3 -B code/pdf_check.py
python3 -B code/rebuild.py ../gst102-typeset
python3 -B code/pdf_check.py ../gst102-typeset
~~~

The recorded versions are Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6 with MuPDF 1.26.11 and pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). Use the fonts and packages in paper.tex. On systems with RLIMIT_AS, limit.py sets a soft address-space ceiling of 27,500,000,000 bytes or a lower existing limit. On other systems apply an equivalent external limit. Run the tests sequentially. The scripts use no network services. The digest file covers all other members by relative path.

The mathematical replay compares fourteen outputs line by line and regenerates nine tables in a temporary directory, comparing all bytes. For separate copies of the outputs, choose unused paths.

~~~sh
python3 -B code/order_tables.py --export ../gst102-orders
python3 -B code/doubles.py --export ../gst102-circuits.tsv
python3 -B code/tree_paths.py --export ../gst102-paths
~~~

| Programs | What to check |
|---|---|
| incidence.py, samples.py | Full local rings at double nodes, octic rows, left kernel and consistency of the augmented system. Nine artificial systems include failures at orders 2, 3, 4 and 5. The worked example is (58)–(59). |
| local_check.py | Ten identities for (7), the full leading column at infinity, interpolation at the eighteen nodes, the augmented rank, triangular coefficient tests and rescaling in (18)–(19). |
| jet_direct.py | A second calculation of all 18 equations by substituting into the factors before division, using integer coefficient dictionaries. |
| sign_recount.py | A second enumeration of the six charts, the 224 affine assignments and the two groups of 15 endpoint tests. |
| tree_paths.py | Reconstruction of all 576 branches and their leaf ranges. Four-slot assignments are grouped by order and checked with their exact multiplicities. |
| jet_check.py | Exact coefficient expansion of all 18 equations in 48 symbols through second order and the seven reduced discriminant weights. |
| doubles.py, extras.py | Signed minors for 21 choices, shared cofactors, 76 input words, endpoint signs, two root substitutions and 39,366 affine sign assignments. The 15 pairs undecided in doubles.log concern only the shared-cofactor check. Equation (31) includes the further restrictions. |
| reduced.py, extra_count.py | The constant pivot, 15 degrees, two slope reductions, 455 and 105 products, Euler identities and the augmented determinant. The preliminary plain-minor estimate in reduced.log is superseded by (48). |
| treecheck.py, audit.py | Two integer verifiers using separate reconstructions of the residual positions and comparisons. The second also enumerates placements of quadruples. The old modules residual.py and second.py are imported as support routines. |
| tree_mutations.py | Twelve changes of the proof for input row 6, tested separately by each verifier. |
| order_tables.py | Both input digests, both verifiers on every tree, orbit membership and six output tables. |

In results/, trees.tsv refers to the original 76 input rows. survivors.txt removes the 28 excluded words without sorting. orbits.tsv and endpoints.tsv number the remainder afresh. charts.tsv counts the orders of A,G,K,B with the two endpoint signs. candidates.txt gives the profile, residual degrees and count. The table branch_ranges.tsv identifies the two premises and leaf ranges below each branch. The table placements.tsv distinguishes slot assignments, compressed orders and side checks. The table circuits.tsv reports primitive relations on five remaining directions after choosing two quadratic splits.

## Using the incidence routine

Add code/ to the Python import path. For rational input, incidence.gst(values) expects a,b followed by the linear and constant coefficients of F,H,I,J,L,N,O in that order. It checks the 18 equations and open conditions before constructing a system. The routine incidence.trial(system, order) requires a one-dimensional tangent space and fixes the first nonzero tangent coordinate. It returns the first failed order, or None if the requested finite range passed. The recurrence is intended for short exact experiments. There is no search for algebraic witnesses and the theoretical cutoff has not been executed on a GST realization.

## PDF integrity

Each of two clean directories received two pdfLaTeX passes. The distribution PDF is the standalone file read back after storage, which changed the bytes. Both builds and that file agree on the extracted text and RGB pixels at 100 dpi for every page. The page, log and source digests appear in results/pdf_check.json. Different TeX packages, fonts or renderer versions can change these digests.

| PDF | Bytes | SHA-256 |
|---|---:|---|
| Clean builds A and B | 275,569 | 4d4bffb59cb7142aa636792b301e72366bf29d8b1173d5fc0c7496cb3fb3f10e |
| GST_v3.102_EN.pdf | 323,081 | 73842c60b96cb817ad28e97a28d97784482ee56102d9e7c8678d69a13abd3397 |

The distributed PDF has MD5 b46d54acdf921bf3d450ec0e4a5688de.

The checks cover the stated identities, examples, certificates, counts and document consistency. The arguments about dimension, local rings and intersection multiplicity are mathematical proofs in Sections 1–6. The software does not certify these arguments or establish the existence of a degree-nine realization.
