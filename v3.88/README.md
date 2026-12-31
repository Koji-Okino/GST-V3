# GST v3.88 · Fifty-Four Candidate Profiles in Degree Nine for Five Binary Forms

Preprint · Koji Okino · SD Lab LLC · 19 December 2026  
DOI 10.5281/zenodo.25361284

## Scope of the result

Theorem 1 gives necessary conditions for an exception in degree nine. Of 180 profiles satisfying the degree and plane tests, 54 survive the arguments and computations of this paper. They have total singleton degree 2, 3 or 4. The existence of a tuple realizing any surviving profile is open. A signed word records only the distinct real roots of odd order, their split labels and signs. No word is asserted to come from actual binary forms.

The starting bound in degree nine, degree recovery and the quartic identities use GST v3.87. Nonplanarity, strict positivity, the plane tests and the special restriction for two singletons use GST v3.86. The interpolation determinant comes from GST v3.85. The manuscript contains all new finite tests. No downloaded data or earlier software are needed to repeat the computations.

The English manuscript is GST_v3.88_EN.pdf. Its source is paper.tex. PROOF_ja.md gives the Japanese proof, REVIEW.md lists points for review and ZENODO.md contains the deposit fields.

## How to read the tables

Keep leading zeroes. Each profile has five singleton digits followed by ten pair digits. The pair order is 12, 13, 14, 15, 23, 24, 25, 34, 35, 45. A residual vector consists of ten digits in this same order. The singleton vector is nonincreasing. The pair vector is lexicographically least among relabellings preserving that singleton vector.

| File in results | Rows | Columns |
|---|---:|---|
| profiles.txt | 180 | Profile, residual vector, first applicable stage |
| direct.txt | 180 | Profile and residual vector by direct enumeration of weights |
| orders.txt | 63 | Profile, plane count, count after zero cross charges, count after (32) |
| audit.txt | 3 | Profile with d = 5, plane count, count after (32) by direct gap tracking |
| candidates.txt | 54 | Profile, residual vector, final count of signed words |

The stage one refers to the proof in Sections 3–7. The code quartet applies the clean quartet test. The codes missing12 and cross apply the first two restrictions of Section 8. The codes fourth and cone refer to (29) and (30). The code orders sends a profile to the word search. A profile may fail more than one test. Only the first applicable stage is recorded.

The counts for d = 2, 3, 4 are 449370, 207708 and 68900 words, respectively. The extra 384 words for d = 5 in orders.txt all belong to the profile excluded in Sections 11–12. The last deduction uses the mathematical argument in the paper. Read the table in Section 13 down its columns. One candidate has eight nonconstant pair factors, 17 have nine and 36 have ten. The unique candidate with eight is 111100021122223. Its residual vector is 0000020202 and it has 16 signed words.

## Counter sizes

For each of the 63 searched profiles, at least one difference has residual degree zero. Otherwise the residual sum would be at least ten. Equality would require all ten degrees to be one, contrary to triangle parity. For a difference with residual degree zero, at most nine letters are invisible. After the first visible sign, every later visible sign is forced by the intervening invisible letters. With the initial letter fixed positive, at most 2^9 sign choices survive per unsigned word, including the case of no visible letters. Even distinguishing all 18 remaining units gives fewer than 3 × 18! unsigned prefixes, by summing 18! / k! for k from 0 to 18. Thus each count is less than 3 × 18! × 2^9 < 2^64.

## Reproduction

Use 64-bit Linux with Python assertions enabled, SymPy, PyMuPDF and a C++17 compiler called c++. The reference environment used Python 3.12.16, SymPy 1.14.0, PyMuPDF 1.26.6, MuPDF 1.26.11, GCC 14.2.0 and pdfTeX 1.40.26. For fresh typesetting install pdfLaTeX with the packages and fonts named in paper.tex. The scripts and compiled programs run sequentially with an address-space ceiling of 27,500,000,000 bytes, retaining a lower inherited limit.

Place the archive and standalone PDF in the parent directory of the extracted files. From inside the extracted directory run

~~~
sha256sum -c SHA256SUMS.txt
python3 -B code/verify88.py --archive ../GST_v3.88_distribution.zip --standalone ../GST_v3.88_EN.pdf --rebuild
~~~

Omit the archive and standalone arguments to check only the extracted distribution. Omit --rebuild to skip typesetting. The manifest covers every other file. The verifier compiles three programs in a temporary directory, replays all calculations and compares the results with the saved tables and logs. The --record options are reserved for generating records. Exact comparisons of the replay log, build output and rendered pages depend on the software versions.

To run the mathematical checks separately, use the following commands from that same directory.

~~~
python3 -B code/profiles88.py | diff - results/profiles.txt
python3 -B code/singleton88.py
python3 -B code/other_checks.py
out=$(mktemp -d)
c++ -O3 -std=c++17 code/direct88.cpp -o "$out/direct"
c++ -O3 -std=c++17 code/orders88.cpp -o "$out/orders"
c++ -O3 -std=c++17 code/audit88.cpp -o "$out/audit"
"$out/direct" | diff - results/direct.txt
awk '$3=="orders"{print $1}' results/profiles.txt | "$out/orders" | diff - results/orders.txt
"$out/audit" | diff - results/audit.txt
python3 -B code/summary88.py
~~~

## What the checks cover

- profiles88.py uses the sixteen parity vectors and (4). Its internal labels 0 through 4 correspond to 1 through 5. direct88.cpp enumerates split weights with degree and plane constraints without using (4) to recover the pair weights. Both give the same 180 profiles and residual vectors.
- singleton88.py checks the six rows in (10), expands the quartic and the four quadratics, and verifies polynomial identities in the proof for d = 1. other_checks.py checks indicator values, gradients, factor counts, the cone, cubic divided differences, the local possibilities for excess orders and the clean-edge signs.
- orders88.cpp uses position-dependent signs. audit88.cpp carries signs across invisible letters directly on the three profiles for d = 5. Both begin at the unique real projective root of D_1 with a positive sign, retaining both orientations and any remaining label symmetries. They allow multiplicities left over in pairs. summary88.py checks the final table against the stage outputs.
- doc88.py compares the 39 numbered displays, section counts, ordered profile groups, registration fields, references, PDF metadata, link targets, bookmarks and font embedding. It does not check whether a DOI resolves.
- rebuild.py builds twice in clean directories, twice per directory, using a fixed date. The two build PDFs agree byte for byte. The distributed PDF may have a different byte representation after storage. The ZIP contains the exact standalone PDF. The build logs and results/pdf_check.json identify both representations. pdf_check.py checks extracted text and rendered RGB pixels at 100 dpi on all fourteen pages.

The calculations supplement the proof. The arguments for real roots in Sections 4, 7 and 12, the counts in Section 9 and the local deductions in Section 11 also require mathematical reasoning. REVIEW.md identifies the steps to check.
