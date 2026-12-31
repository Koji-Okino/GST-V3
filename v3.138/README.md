# Generative Structural Theory v3.138

Preprint, 25 December 2026  
Koji Okino, SD Lab LLC  
DOI 10.5281/zenodo.25583349

The English paper and its source are GST_v3.138_EN.pdf and paper.tex. PROOF_ja.md follows the same numbering. ZENODO.md gives the metadata and four direct references. No existence assertion is made for the remaining real order or for scale fibers of length three.

## Replaying the computations

Run from an unmodified extraction with Python 3.12 and the versions in requirements.txt. The recorded environment used Python 3.12.16, python-flint 0.9.0 and PyMuPDF 1.26.6 with MuPDF 1.26.11. Install packages in a separate environment. Run without -O or -OO. The -B flag avoids adding cache files to the package. On platforms with RLIMIT_AS, limit.py lowers the per-process address space ceiling to at most 27,500,000,000 bytes. replay.py runs the checks sequentially.

```
python -B code/manifest.py ../GST_v3.138_distribution.zip
python -B code/replay.py --full
```

The manifest lists every file except itself. The optional ZIP argument also checks every member against its extracted copy. Without the argument, the manifest command checks the extracted tree. Keep all generated files outside the tree.

The default replay has nine checks. The --supplement option runs four additional checks. The --full option compares all thirteen outputs with results/*.log, allowing for system line endings. The predecessor and fresh TeX checks are separate. The proof uses integer or rational polynomial identities. Modular computations provide additional comparisons.

## Real orders and certificates

- real138.py expands the fourteen orbits in data/orbits119.tsv and verifies twelve cubic identities. Its final count of six words in two orbits is intermediate. four138.py then excludes orbit 1, leaving only the two words of orbit 2.
- The entries of real138.json are [representative, word, pole slot, square pairs, weights]. A pair stores the integer coefficient vectors for a positive linear test and a linear form to be squared. Each weight is [index, integer] in the concatenation of strict products, equation products and extra square terms. Slot and column indices start at zero.
- simple137.py and cubic135.py generate the basic tests and their products. The double-letter argument is '-' for these simple marks. In sparse monomials the weight-one indices start at 1. Their order is the nonzero finite positions, the hidden sums in FHIJLNO order with present letters omitted, and the four W entries. Products of hidden pairs start at 30, then the U, V and Y entries start at 40, 50 and 60. Primitive basic tests keep their sign and first occurrence. At weight four the chart order within each contrast is used.
- four138.json stores [pole slot, four pivot lists, strict terms, equation terms]. A strict term is [factors, integer] with [weight, zero-based index] for each factor. An equation term is [[weight, zero-based index, free-variable indices], integer], with free variables 1 through 11. The four systems have constant determinants 1, -8, -4 and -18. The 1,001 quartic entries are tested after substitution, in contrast to the 11,048 cubic entries in the original variables.
- dense138.py uses dense135.py and series138.py for the alternative cubic calculation. fullfour138.py checks the weight-four tests, collects terms before substitution and uses integer arithmetic after a common scaling. These two checks test all 12,045 one-unit weight changes. For the quartic this uses the equivalent test that every individual substituted column is nonzero once the full sum vanishes.

## Complex fibers

- cubics138.py verifies the two constant-term factorizations, constructs the two proportionality cases, forms resultants and checks both exact gcds. cubicsmod138.py uses the same six input polynomials and a modular Sylvester calculation.
- The other complex checks start with the 26 polynomials from endpoint137.tests(). All slice coefficient arrays are in increasing power order. half138.py verifies both primitive minor tables half_0.json and half_1.json by integer interpolation, checks their gcd and tests the boundary evaluation.
- leading138.py checks polynomial row relations at infinity. For syzygyK_J.json, K is 0 for u and 1 for v. J counts stages from zero. Each entry is [pivot, coefficients], with row numbers as keys and polynomial coefficient arrays in the other parameter as values. At each stage keep the nonpivot rows and append the relations in file order. See equations (37) through (41) for the normalization and successive divisions. No floating point rank decisions enter the proof.
- factors138.py verifies the axis factors, reflected polynomial identities, diagonal symmetries and two boundary substitutions. slices138.py reconstructs D0(2,s), D0(3,s) and D0(s,2) in slices137.json and horizontal138.json, and checks the gcds before and after division. It does not expand the degree-bounded resultant in (52).
- cross138.py checks the five slice tables on a new set of nodes modulo 1,000,033 and tests the nullities of truncated block matrices at the two infinities with the other endpoint fixed at 2. These specializations do not replace the polynomial certificates.
- documents.py checks the paired displays, abstract, references, certificate table and metadata. pdf_check.py verifies the recorded PDF, logs, extracted text and rendered pages. It also checks that the command on page 19 contains the two ASCII hyphens in --full.

## Source comparisons

Supply the four unmodified distribution ZIPs for v3.119, v3.129, v3.136 and v3.137 in one directory. Their names have the form GST_v3.119_distribution.zip.

```
python -B code/priors138.py ../priors
```

The expected output is in results/priors138.log. This verifies the archived digests, internal manifests, paired displays, selected statements and the six inherited files. It does not prove the cited results anew.

## Rebuilding the paper

Provide a new directory outside this package. The script runs two clean two-pass pdfLaTeX builds with fixed time and shell escape disabled. The recorded output used pdfTeX 1.40.26.

```
python -B code/rebuild.py ../fresh_build_138
python -B code/pdf_check.py ../fresh_build_138
```

The archived English PDF has the same bytes as the standalone file. Storage metadata can change the file digest after typesetting. Its hash and the raw TeX hash are recorded separately in results/pdf_check.json. Strict mode compares both fresh TeX outputs against the raw digest and checks each extracted page text and RGB rendering at 100 and 200 dpi against the distributed PDF. With a different TeX installation, the following comparison permits a different raw digest but still requires identical fresh builds, text and pixels.

```
python -B code/pdf_check.py --visual ../fresh_build_138
```
