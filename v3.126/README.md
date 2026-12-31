# GST v3.126 · Preprint

23 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25530391

The English preprint `GST_v3.126_EN.pdf` has 15 pages, six sections, four theorems and 45 numbered displays. The English source is `paper.tex`. The Japanese proof is in `PROOF_ja.md`. See `ZENODO.md` for the bibliographic record and `REVIEW.md` for the scope of verification.

Theorem 3 bounds the length by two when the two endpoint parameters agree. Theorem 4 concerns only fibers of length three with constant h. The real inequalities of Theorems 1 and 2 leave the seven orders of v3.125 open.

## Reproduction

Run these commands from an unmodified, newly extracted directory. Keep all logs and new build directories outside the extracted tree. Use Python without optimization. The -B option avoids adding bytecode files.

```sh
python3 -B code/manifest.py ../GST_v3.126_distribution.zip
python3 -B code/replay.py
python3 -B code/documents.py ../GST_v3.125_distribution.zip
python3 -B code/rebuild.py ../new-build
python3 -B code/pdf_check.py ../new-build
```

The manifest lists the other 40 files. With the ZIP argument, the first command also compares all 41 archive entries with the extraction. The last three commands are additional provenance and typesetting checks. The manifest checker can run without a ZIP argument. Only the third command requires the previous distribution. A run of replay.py --quick skips the second, slower computation of the two large resultants. The full run compares eleven standard outputs to the archived logs. Newline conversion is allowed for those comparisons.

The tested environment used Python 3.12.16, SymPy 1.14.0, python-flint 0.9.0, PyMuPDF 1.26.6 with MuPDF 1.26.11, and pdfTeX 1.40.26. Install the three Python packages at these versions for exact replay. The PDF checker compares renderer versions and page digests. To regenerate the paper use pdfLaTeX with the packages named in paper.tex, including the Palatino, Helvetica and Courier fonts. Run two clean two-pass builds in a directory that does not exist yet. If another TeX version produces different binary output, use the following command to test exact page text and RGB pixels at 100 and 200 dpi while allowing a different TeX binary digest.

```sh
python3 -B code/pdf_check.py --visual ../new-build
```

Run one command at a time. On systems supporting RLIMIT_AS, limit.py caps each process at 27,500,000,000 bytes or the lower inherited limit. Enforce the same ceiling for the whole job externally when needed. The calculations for this release ran in the cloud.

## Evidence by section

| Section | Programs | Purpose |
| --- | --- | --- |
| 1 | poles126.py, mirror126.py, documents.py | Rebuild the 165 contrasts, five charts, fourteen integer certificates and reflection table. |
| 1, 4, 6 | identities126.py | Check the intermediate linear identities, gap endpoints, nonzero products and specialized affine coefficients. |
| 2 | real126.py | Check the congruences after multiplication, leading coefficients and rational arithmetic behind the analytic bounds. |
| 3 | cubics122.py, rows126.py, direction126.py | Form the scale polynomials, affine rows and twelve tests. |
| 4 | eliminate126.py, direct126.py | Form the determinants, strip the specified factors, interpolate both resultants, check the gcd, and compare every coefficient with multivariate FLINT resultants. |
| 4–5 | special126.py | Check all seven terminal factors and the other three charts. |
| 6 | half126.py | Verify exact divisions and the final gcd. |

The letters of a signed word are read cyclically from A. In poles126.py, each certificate contains a positive string, a negative string, signed coefficients on differences from the first retained sum, and nonnegative coefficients on strict gaps. Repeated letters encode multiplicities. Adjacent real gaps come first, followed in row order by finite sides of forced residual gaps. The code checks equality of integer coefficient vectors including the named residual roots.

The document checker reads the comparisons in (3). It verifies the five mark orders and the fourteen oriented coefficient vectors against the certificate targets, up to positive scale. It checks the two direct comparisons with zero by expanding in adjacent gaps. It then reverses each of the sixteen inequality signs separately and requires rejection. The eight other negative tests run in `negative126.py`.

In direction126.py the key main uses s before compression and the same polynomial slot for D afterwards. The keys sum, x, p refer to S, X, P in (38). The endpoint correction to Q in cubics122.py is a multiple of the difference in (24), identically zero in each chart. The signs and constant factors of primitive polynomials have no effect on the zero sets. See the explicit normalized gcds in the paper.

The ZIP contains the two inherited order tables. Their filenames refer to the versions that produced them. The PDF in this ZIP is the same file as the separately supplied English PDF.
