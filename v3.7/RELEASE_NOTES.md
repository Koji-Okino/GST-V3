# GST v3.7 final release

Date: 2026-12-12  
DOI 10.5281/zenodo.25073527

## Changes from research draft 01

- Correct the PDF rendering of the initial-generation option to two literal
  hyphens: `--write-evidence`. The LaTeX source now uses
  `\texttt{-{}-write-evidence}` to prevent a hyphen ligature.
- Replace draft labels with final-release labels and rename the English PDF
  to GST_v3.7_EN.pdf. The public archive is GST_v3.7.zip.
- Update release documentation and record the final reproduction checks.

The mathematical statements and proofs are unchanged. All Python modules,
codebooks, certificate JSON, results JSON, generated table fragments, source
provenance manifests and ZENODO.md are byte-identical to research draft 01.
The Japanese proof remains PROOF_ja.md; no Japanese PDF is distributed.

## Input provenance

The supplied input files match the draft hashes reported by the author:

- Draft ZIP: 261,264 bytes; SHA-256
  `26387ae6153ee9511927eebf6f62e338e6757162b805dd3fe0a247e23787736a`.
- Draft English PDF: 196,303 bytes; SHA-256
  `3d7b51152ae3ed22479d327fb15fb7293575f5b7c3c84d6fb64fbb4d30ccc033`.
- All 31 entries in the input archive's SHA256SUMS.txt were verified.

## Review report supplied by the author

The author supplied a review report for this release. It reports
agreement on 16 checks, no required mathematical correction, and the optional
PDF command-display correction W1, implemented in this release.

Reported checks include 3,000 small random families against exhaustive
assignment search; the 54-cell obstruction and all 25 nodes / 87 orientations;
embeddings for B_3=6 through 20 at storage 78 and 79; 181 codebooks against
2,744 cells; approximately 2.15 million cells for joined records; fixed-horizon
nested constructions for dimensions 2 through 5; and the 484-node / 4,020-
orientation supplemental certificate.

These are statements of the supplied report, not fresh claims about access to
its 19 check files or the associated review record. Those files are not included here and
were not inspected for this final packaging. The supplied report characterizes
its work as author-side checking, not independent scientific verification.

Its explicitly stated limits are retained:

- The separate exhaustive assignment search for the storage-66 family stopped
  at its imposed limit and did not yield a conclusion. The recursive certificate
  check is the reported basis for nonexistence.
- Recovery of the initial class at storage 66 and 67 was not rechecked in that
  review; it relies on GST v3.3 and v3.4.
- An initial slow check run was stopped after 4 minutes 49 seconds. The reported
  results came from the normally completed second implementation.
- Two of 11 initial mutation controls were ineffective by construction. The
  corrected second set reportedly detected all 11 mutations. Earlier files
  and outputs were retained by the reviewer.

## Final-release checks

RELEASE_CHECKS.txt and the reproduction/ logs record the checks actually run
for this release. Exact reproduction does not constitute independent scientific
verification or a fresh proof of the inherited GST classifications.

The universal consecutive early-storage endpoint remains between 55 and 65.
No exact endpoint or classification of all larger rings is claimed.

## Distribution

The standalone English PDF and the PDF inside the ZIP are identical.
SHA256SUMS.txt covers every other archive member. Publication to Zenodo is by
Koji Okino; ZENODO.md is the canonical registration text.

After the final files are downloaded, copy GST_v3.7.zip and GST_v3.7_EN.pdf to
both designated V3/v3.7 directories and read them back to compare all 64
hexadecimal SHA-256 digits with the delivery hashes. Access to those local
Windows destinations is not asserted by this archive.
