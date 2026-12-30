# Generative Structural Theory v3.190 — A Complete Fifth Laurent Coefficient Criterion, Mixed Multipliers and Conic Obstructions

Final distribution · Preprint · 2026-12-30 · DOI 10.5281/zenodo.25757920  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813

The archive contains 47 files including SHA256SUMS.txt with 46 digests. GST_v3.190_EN.pdf has 24 pages, four sections, three theorems and two propositions. The source is paper.tex. PROOF_ja.md has 655 lines with the same 44 numbered and five unnumbered displays. ZENODO.md gives the registration text. The three theorems, the two propositions, all 44 numbered formulas, both input tables and all three result tables are unchanged from the reviewed draft.

## Changes after review

Section 1 identifies the radical of the multiplication pairing and specifies the bound used from [3]. Section 2 details the denominators and pivot condition and derives an additional recurrence in centered coordinates. Section 3 resets the generator hypotheses, identifies the quotient controlling minimality, and explains the lifting range and the specialization for general indices. Section 4 spells out the local argument for (37) and lists all six exclusions with their degrees. The counts concern candidates. They do not establish existence.

Three checks supplement the ten original checks. They repeat the finite proof by a different algorithm, test 18 rational identities with symbolic indices and regenerate the exclusion tables by common endpoints. These internal checks share mathematical premises. Independent peer review and a comprehensive assessment of novelty remain outstanding.

## Reproduction

Extract in an empty directory and run the following from its root. Do not store build outputs or bytecode in the extraction. The second command also checks the external archive.

    python -B code/replay.py --full
    python -B code/replay.py --full --archive ../GST_v3.190_distribution.zip

The driver verifies the exact tree and compares the output of each check with the log in results. Assertions must be enabled. Tested on Linux with CPython 3.12.16, python-flint 0.9.0, SymPy 1.14.0, PyMuPDF 1.26.6 and g++ 14.2.0. Use a C++17 compiler selected with CXX if needed. The default flags are -std=c++17 -O3 -fopenmp and, on x86-64, -march=native. The Python spot check compiles its small harness with -O0. Set SERIAL190=1 to omit OpenMP. Set GENERIC190=1 to omit local CPU tuning on x86-64. Use a writable temporary directory allowing executable files. No network service or earlier archive is needed to rerun this version.

The budget is 27,500,000,000 bytes. On systems with RLIMIT_AS the driver and checkers apply a per-process virtual memory ceiling of 1,500,000,000 bytes or an existing lower limit. Child processes inherit it. Up to three checkers run at a time. Each of the three full rank checkers uses one compiler or test executable at a time, with up to four OpenMP threads per test executable. Use an external cap on systems without RLIMIT_AS. The rank checks compare ordered summaries. Thread scheduling can change the order of intermediate scalar output, which the main checker matches by triple. To compare the serial results with the same logs, use

    SERIAL190=1 python -B code/replay.py --full

The replay is offline. For a minimal installation in a fresh environment with a compiler available, install the Python dependencies with

    python -m pip install python-flint==0.9.0 sympy==1.14.0 PyMuPDF==1.26.6

## The 13 checks

Run an individual check with python -B code/NAME.py. To verify the new finite proof alone run fifth190.py. For a short rational example start with example190.py.

| NAME | What is checked |
| --- | --- |
| fifth190 | All 17874 row assignments and full ranks, H and S modulo 65521 and D modulo 1000000007 |
| second190 | All assigned ranks again, with 65519 and 1000000009, reversing part order and changing normalization for H and S |
| centered190 | All 17874 certificates modulo 65537 in centered coordinates, including a separate expansion of the seven minors over the integers |
| symbolic190 | Eighteen rational identities with symbolic indices for selected steps of (18) through (30) |
| incidence190 | Residual degrees and common endpoints, a second scan of all 399 profiles with both resulting tables compared byte for byte |
| spot190 | Separate direct expansion of 200 selected matrix entries in Python |
| example190 | Two rational computations at (7,10,29), including ranks in the original weight space |
| minimal190 | Rational tests of 67 small and 271 large cutoff examples |
| kernel190 | Truncated node kernels for nine examples, 83 generator weights |
| series190 | Inclusion and exclusion for 3460 triples, 56149 successive dimensions |
| conic190 | Identities and profile scan, including comparison with the two retained tables |
| documents | Metadata, displays, PDF, assignment statistics and totals |
| tamper190 | In-memory edits, file additions and deletions, paired and separate equation changes |

## Scope of the computation

The input data/open189.tsv is the exact final list in [1], including only cases still open after its overlap check. Theorem 1 uses the finite reduction and lowest length ranks of [1]. The new proof computation is the exhaustive first check above. The second check shares the same mathematical identity, assignment, code for the scalar determinants, centering for H and S and rank routines. A full column rank modulo one admissible prime suffices. This is a proof by explicit finite computation conditional on the cited results. It does not require a probabilistic inference.

Each row of results/fifth190.tsv gives e,m,q,i,j,k, the complementary weight r, one test and the ranks certified for that test. Zero denotes an unused field. The assignment is part of the certificate and does not assert that other tests would fail. The verifier checks the complete ordered list and constructs the specified matrices from the defining recurrence. It never uses reported ranks as matrix entries. The D rows are the 331 with r at most 60 and 15 additional rows. H17 and H20 use both weights, while S14 stacks all seven multiplier tests. The C++ sources are compiled in temporary storage. minors190.py expands the seven full determinants from the coefficient rows of [1] and writes a temporary table. No numerical tolerance is involved.

For H and S, the recurrence weights are at most 44, em is below 10000, e+m is at most 292, r is at most 921 and both primes are below 66000. The adjusted linear factor is positive. Each delayed elimination adds at most 336 products of reduced residues per entry. The polynomial coefficient accumulation has fewer than 50 powers per scalar and centered monomial pair. These sums fit in unsigned 64 bits. For D, r is at most 106 and all products for elimination are reduced after each difference. The largest code for a partition uses 56 bits. The two rank computations for D share the same code with opposite orders of recursion.

Theorems 2 and 3 and the two propositions use algebraic arguments. The profiles in data/gap189.tsv are from [1]. Use python -B code/conic190.py --out /path/to/new-directory to regenerate gap190.tsv and boundary190.tsv outside this tree. Profile digits give degrees in the order 1,2,3,4,5,12,13,14,15,23,24,25,34,35,45. The edges field gives residual degrees in the corresponding pair order. The status field is inherited. The 393 retained profiles are candidates. The table gives no existence claim.

## Additional algebra and arithmetic checks

The third run uses the same residue identity and case list. The implementation in center.cpp uses the vector fields on page 9 and works directly with centered moments, including parts above nine. The row spans agree at every cutoff by the triangular change of basis. For D it uses the centered columns behind (8) and the same six tails as (10). For S it expands the operators on full polynomials in T, takes polynomial remainders, and forms minors recursively. In audit_minors.py all 3122 coefficient terms and 1028970 determinant terms are compared over the integers against the row and permutation expansions. It then checks the 336 columns using elimination with column pivoting. This check reuses the mathematical construction of the minors and the FLINT polynomial library.

In the primary H and S programs, a recurrence numerator before reduction is bounded by 66000 times (66000 + 10000 + 921 + 42 times 10000 + 44), below 2^37. At most 177 products enter a scalar row before elimination, followed by at most 336 pivot updates. Their sum is below 514 times 66000 squared. In direct.cpp each signed elimination difference has absolute value at most twice 1000000009 squared. The recurrence numerator is below 2 times 10^15 in absolute value since the total split multiplicity is at most 104 and the total join weight at most 106. The direct partition encoding and the single-byte parts are checked on the specified range.

In the centered run the absolute coefficient sum of the recurrence is below 2300000 for weights at most 106. A product of this bound with 65536 squared fits in a signed 64-bit integer. The delayed scalar elimination and the final normalization need at most 514 times 65536 cubed. Separate processes are used for H/S and D. The direct run stores at most 3511700 moments and 64000000 terms, with 16-bit coefficients checked on insertion.

## PDF verification

The standalone English PDF and the copy in this archive are the same saved file. Storage can add provenance data. The stored file has SHA-256

    2e5faced3a15a2781a868ee0fad12b5783d246a94f12efc842bd1b5659ce0f7f

The original build with pdfTeX 1.40.26 has SHA-256

    906eae99e574f905611f85473dc4b56ebf3c86ef86baa3cf8294f61913dcec39

Copy paper.tex to a separate build directory. In that directory run the following TeX command twice with the same environment.

    export TZ=UTC SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=GST_v3.190_EN paper.tex

From the extraction root run python -B code/documents.py /path/to/fresh.pdf for text, external links and RGB comparisons at 100 and 200 dpi. Add --strict to require the original build hash as well. A different TeX installation or font set can change bytes or page layout. With pdfTeX 1.40.25, use the ordinary comparison first. A failure of the extra hash test alone means only that the original build bytes were not reproduced. Even with 1.40.26, distribution patches and font maps can affect bytes. The default replay checks the saved file and requires no TeX installation.

## Direct inputs

The three earlier archives were checked separately with their own replay drivers, including archive comparisons. The 50 checks identify the inputs and do not reprove every inherited result. The two input tables are byte copies of the corresponding results from [1]. Numbering follows ZENODO.md. The optional symbolic189.py in [1] also reproduces the seven scalar ranks 14, 10, 4, 2, 2, 1 and 50 by polynomial calculations. Its last test uses the exceptional substitution at e = 6. This optional reconstruction is separate from the 50 replay checks and the 13 checks here.

| Reference | Version | Checks | Archive SHA-256 |
| --- | --- | ---: | --- |
| [1] | v3.189 | 22 | 5999f8db7b2d24cb2270b9e719b8c247c558db15930ee53ff6bac0b1b8d11f84 |
| [2] | v3.184 | 12 | d40eb8f4ee04ea5340c35f2fab814b0c8e2a54b3eafefae47150799dc3bb484d |
| [3] | v3.188 corrected | 16 | 4aa2ea0e6b0480cece29e4910654377eaa045a8c496966c70e3f77314cce371b |
