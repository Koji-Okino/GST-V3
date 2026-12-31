# Generative Structural Theory v3.143

**Complex Scale Fibers of Length at Most Two for Five Binary Forms of Degree Nine**

Preprint · Koji Okino · SD Lab LLC · 25 December 2026
DOI 10.5281/zenodo.25603211

The English paper is GST_v3.143_EN.pdf. Its source is paper.tex.
PROOF_ja.md gives the Japanese proof with the same numbered displays.
ZENODO.md contains the registration text. Theorem 1 is restricted to the complex
scheme in (1)–(3). Theorem 2 counts necessary profiles in the separate real problem.
The two projection degrees in Theorem 3 require the scalar in (33) to vanish.

## Verification

Extract the ZIP into a new directory. Start in that directory. Use a 64-bit
Python 3.12 environment with the versions in requirements.txt. The reference
platform used CPython 3.12.16 on Linux. Keep optimization disabled. The proof
checks use assertions. No network access is needed once the packages are present.

~~~text
python -B code/manifest.py
python -B code/replay.py --full
~~~

The default command without --full compares eight logs, using the saved modular
gcd and exact rational expansions. The option --supplement runs the four larger
recomputations. The full run includes all twelve. A mismatch or a failed assertion
gives a nonzero exit. The order of completion can vary. The console logs in
results/ are compared per script, with line endings normalized.

The full command runs up to four checks at once. The two determinant checks
can use four workers for layers and three for columns. Allow several minutes.
Use --serial together with --full to run one check with one worker at a time.
Keep aggregate computation below 27,500,000,000 bytes. The per-process address
space guard in code/limit.py on platforms with RLIMIT_AS does not enforce an
aggregate limit. The reference run used a machine with less than 11 GB RAM.

## Computation map

* recompute143.py recomputes both modular projections and all coefficients of
  data/G1787.json from data/F139.json and data/K142.json. The two input arrays,
  indexed first by the exponent of u, are inherited from the previous work.
  The earlier proof of the sixteen boundary exclusions is used in Section 1.
* residues143.py checks the full remaining factorization, the seven simple
  factors, all partner restrictions and their Jacobians. trace143.py checks
  ten exact norm calculations. Axis 0 means the first endpoint.
* centers143.py checks the new order bounds and local forms at the eight
  special centers. The earlier bounds explicitly cited in Section 3 are inputs.
* layers143.py uses jets143.py to recompute data/layers143.json. Each record is
  [job,L,H,N,polynomials]. The job holds the two centers, shear, weights,
  target order, number of requested layers and extra precision. L is computed
  using only previous support bounds. H uses all established bounds. The data
  are lists of rational strings in ascending exponent order. A support-only
  task has an empty polynomial list. The layer log records the two centers,
  shear, weights, target order, L, H, N and number of stored polynomials.
  Running layers143.py --jobs 1 is also supported.
* columns143.py starts at the same 26 polynomials in endpoint137.py. It keeps
  the full multipliers, uses right relations and compares all 339 orders
  and all evaluations of retained layers by exact arithmetic. Its log gives
  a, b, s, A, B, m, the number of samples and the number of layers, in that
  order. To run this check by itself with one worker use
  python -B code/columns143.py --jobs 1.
* integral143.py checks every rational denominator and each multiplication
  matrix for the derivative inverse in (20). It recomputes the 19 intermediate
  stages over the rationals and in the residue field by Horner evaluation.
  The last obstruction in each of the 17 rows is tested in the residue field.
* contact143.py tests all 121 ordered pairs, checks the sector cover and
  compares each exact lift with reduction. The last column of each weight
  row gives the counts discarded at successive positive orders, starting
  at one. A dash means there was no common retained root. The letter h in
  a center name denotes the conjugate of g. The two extra sheared ordinary
  faces are used only as sector endpoints.
* star143.py reads data/profiles142.txt and compares the filtered words with
  data/profiles143.txt in their original order. Entries are singletons then
  lexicographically ordered pairs. quadric143.py uses exact arithmetic in the
  real quadratic field with positive square root of five.
* documents.py checks metadata, all numbered displays, the replay command
  and the correspondence of tables (21), (25), (26), (31) with logs.
  pdf_check.py verifies the PDF and the archived build records.

## Checking the determinant a second way

In columns143.py a finite slot uses (u0+x)/k and an infinite slot uses 1/x.
The endpoint degrees of the 55 rows sum to 857 and 852. Clearing denominators
therefore contributes the corresponding powers of k or x. At infinity the
substitution of (11) is applied to the entire polynomial in each row. Its
triangular action on the columns contributes a power 495 for that slot.
No column penalties are used here. Divide out the homogeneous denominator
of (4) and the following additional powers to obtain the local form.

| Slot | Finite center | Infinity |
| --- | --- | --- |
| First | k^(857-58) | x^(857+495-58-322) |
| Second | k^(852-56) | y^(852+495-56-326) |

The program removes row and column powers of the parameter and uses exact
row reduction on each constant matrix to find the right relations. Each
free column is replaced by a combination with pivot columns, verified to
have zero constant term, and divided by the parameter. The program records
the permutation signs, diagonal multipliers, integer contents and remaining
precision. For a regular matrix W it puts U = W(0)^(-1) W - I. The identity
log det(I+U) = tr log(I+U) follows by differentiating both sides and checking
the constant term. Truncating the two formal series and exponentiating gives
the required coefficients. Comparison uses cross multiplication against the
stored polynomials evaluated at each sampling point. The 10 settings without
stored layers are checked for vanishing order alone.

## Separate checks

To compare the archive with its extracted files pass the ZIP as the sole
argument to code/manifest.py. Keep the archive outside the extraction directory.
The optional predecessor check expects GST_v3.N_distribution.zip for N equal
to 121, 137, 139, 140, 141 and 142 in a separate directory. It verifies the
six pinned archives, 289 internal hashes, 335 pairs of displays and 33 copies
of 13 inherited files. It also locates cited statements. Earlier proofs are
used as published results and are not rederived by that comparison.

~~~text
python -B code/priors143.py ../priors
~~~

Compare stdout to results/priors143.log. The six ZIP files are not bundled.

## PDF builds

Use pdfTeX 1.40.26 and the packages and fonts recorded in results/tex_build_A.log.
The rebuild directory must be new and outside this archive.

~~~text
python -B code/rebuild.py ../build143
python -B code/pdf_check.py ../build143
python -B code/pdf_check.py --visual ../build143
~~~

Each build uses two passes with the epoch and job name fixed in rebuild.py.
Strict mode requires byte identity with the archived typesetter output. Visual
mode still checks the two new builds against each other and checks all page
texts and RGB renderings at 100 and 200 dpi against the distributed PDF. It
can tolerate a different typesetter hash. The distributed PDF can carry
additional storage metadata. Both hashes are recorded in results/pdf_check.json.
