# GST v3.123 · Preprint

Koji Okino · SD Lab LLC · 23 December 2026  
DOI 10.5281/zenodo.25530280

The English article is GST_v3.123_EN.pdf. Its source is paper.tex. PROOF_ja.md gives the Japanese proof with the same 65 displays. ZENODO.md contains the publication metadata. REVIEW.md gives review questions, dependencies and reproducibility details. The previous distribution remains a separate publication.

## Reproduction

Run in a fresh extraction with Python 3.12, NumPy 2.3.5, SymPy 1.14.0 and PyMuPDF 1.26.6 (MuPDF 1.26.11). Use UTF-8 and enable assertions. No numerical solver is required for verification. The TeX checks additionally use pdfLaTeX, the fonts and packages of paper.tex and two clean two-pass builds. Keep the build directory outside the extracted tree. Do not use an existing build directory.

```sh
python3 -B code/manifest.py ../GST_v3.123_distribution.zip
python3 -B code/replay.py
python3 -B code/neg123.py
python3 -B code/rebuild.py ../build123
python3 -B code/pdf_check.py ../build123
```

The optional argument to replay.py is a directory containing GST_v3.122_distribution.zip. This adds a comparison of the previous archive with the 22 inherited files. Without that argument, sources123.py checks their internal digests. The readable archive member list and digests are in SHA256SUMS.txt, which omits itself.

The portable visual check is `python3 -B code/pdf_check.py --visual ../build123`. It still requires matching renderer versions, matching extracted text and RGB pixels at 100 and 200 dpi, and identical bytes between the two new builds. It reports whether those builds have the archived TeX digest. A successful visual comparison alone does not certify equality to the original TeX bytes. The PDF inside the ZIP is the separately distributed file.

The main replay checks 20 outputs under results, one at a time. The mutation suite works on a disposable copy and has its own output file. Scripts using resource limits cap the available address space at 27,500,000,000 bytes or a smaller existing limit where supported. Use the same overall ceiling where the operating system provides no such interface.

## Real orders

* The fourteen seed words and their 48 source rows are in orbits.tsv and survivors.txt. The earlier five- and four-double checks are double119.py and four120.py. The complete three-double enumeration is crosscheck121.py. Its 18 survivors feed weights122.py, which checks the 132 earlier identities with the recorded weights and recovers remaining122.json.
* real123.py checks the six words in (3), reflection at the required order, all forced gaps used, the formal exponents for the product comparisons and the two pole sums. The inequalities in Section 2 are proved in the text.
* census123.py reproduces (19) and (20) with no pruning of the 48,120 insertions. The counts 44, 83 and 160 are numbers of available records with at most two inserted marks. Each is verified, whether used in a deletion or not.
* The input and intermediate lists two450.json, two200.json, two151.json and two108.json contain [word, doubles]. The final list remaining123.json has 83 records [representative, word, doubles]. The row number is recovered by deleting the doubled letters. Slot indices distinguish repeated occurrences. A word fixed under reversal and relabelling need not represent a geometric fixed point.

## Exact integer certificates

All indices start at zero. Each coefficient list consists of [row, nonzero integer] in strictly increasing row order, with gcd one. For each identity at least one strict row has positive weight and every used inequality has positive weight. Equalities may have either sign. The files contain the proposed integer identities, so only the row construction and integer summation are needed.

1. ratio123.json uses [word, doubles, r, s, weights]. In ratio123.py visit the primitive contrasts of (19) in lexicographic order. Use strict rows first, starting with log 2, log 3 minus log 2 and twice log 2 minus log 3. Append successive differences on the increasing-index arc and then the decreasing-index arc from r to s. Append the available lower and upper comparisons in (23), in that order per contrast, then all equalities. Variables are the other real slots in word order, the hidden pairs in FHIJLNO order, C, log 2 and log 3. See the example on page 8.
2. shared123.json uses [word, doubles, weights]. shared123.py expands (24) for all r less than s in lexicographic order, dropping repeated rows within each type and keeping the first occurrence. Strict rows precede equalities.
3. ptolemy123.json has the same record format. Append the weak rows (26) after the equalities in lexicographic quadruple order, using the five ordered weight pairs in (26). recheck123.py reconstructs all three files using a separate sign walk and coefficient construction.
4. pairs123.json uses [representative, word, doubles, weights]. Use the two letters as poles in alphabetical order. The exact row order is given by pair_system in four120.py. Strict products and hidden pair bounds come first, followed by weak forms and then equalities. pairs123.py checks the identities and final list. confirm123.py reconstructs the same weights in a sparse basis using the charts of crosscheck121.py.

## Complex results

* cubics122.py builds the two quotients. endpoints123.py checks 12 symbolic identities and performs the ten eliminations of (45) over the rationals. Its correction of Q by a multiple of the endpoint relation preserves its values and specializes to zero on the direction space.
* affine123.py uses the nineteen equations from degree112.py in the order specified in Section 5. It verifies the points and Jacobians over the rationals and both truncated algebras modulo 101. Its preliminary 69 and 45,572 use only the corank bound. jets123.py strengthens these to 97 and 45,544. The two arrays of integers give the six successive Taylor columns in (55), with common denominators 80 and 48, respectively. All nineteen equation values and the four block ranks per arc are checked exactly.
* count123.py verifies the degree arithmetic, trial division and the integer sixth-power inequalities. The reduction of the integer points of each complex hyperplane is a general argument in Section 6.
* documents.py checks equation agreement, the input table, the two matrices, the example, the counts, the metadata and the references. pdf_check.py checks the built and distributed documents.

## Supplemental checks

Run these separately from the 20-log replay.

```sh
python3 -B code/insertion123.py
python3 -B code/dual123.py
```

The first uses successive insertion, the original sign test and deletion by projection onto the retained labels. It prints the former expression (60328), the corrected count (48120), the sign survivors (891) and the successive counts 807, 644, 450. It compares the last list with the stored data.

The second uses the translated equations from affine123.py and computes the dual of each truncated quotient modulo 101. A functional with zero constant component is determined by its thirteen contractions on multiplication by a variable. Each contraction must lie in the preceding dual space. Equating all descriptions of the same monomial enforces consistency, including zero entries. Vanishing on each original generator then suffices, since vanishing on positive-degree multiples follows from the contraction conditions. Adjoin the constant functional at each step. The five printed sequences should equal the full-system column of (53).

## Typesetting environment

The publication builds used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian). The installation lacked the prebuilt format and complete font maps. In a private TeX configuration the format was regenerated using `fmtutil-user --byfmt pdflatex` with the line below in web2c/fmtutil.cnf.

```text
pdflatex pdftex language.dat -translate-file=cp227.tcx *pdflatex.ini
```

The format build reported that language.dat was unavailable and loaded hyphen.tex. The private web2c/updmap.cfg enabled cm.map, cmextra.map, symbols.map, latxfont.map, fpls.map and pazo.map with one Map directive per file. The maps were rebuilt with `updmap-user`. These steps describe the build host. A complete installation can use its existing format and maps.

Draft 02 differed from a second installation on pages 10 and 15. The final source uses an explicit discretionary break in equalities and an unbreakable box for quadratic at the affected locations. The precise cause of the earlier difference was not isolated. A different installation can still produce different PDF bytes. Use the visual check above to compare all text and pixels, then report any mismatch separately.
