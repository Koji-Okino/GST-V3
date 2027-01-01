# GST v3.8 final release

Date: 2026-12-12  
DOI 10.5281/zenodo.25073539

Theorems, codebooks, the finite obstruction and results.json are unchanged
from research draft 01. The universal endpoint remains bounded by 57..63.

- W1: the Japanese proof now records receipt of the draft review summary,
  without a product name, and retains the independent-verification limitation.
- W2: all eleven SOURCES.csv archive hashes now identify the corrected final
  GST_v3.7.zip: 5bee8a5cdf6b95656895ddbdfee776159a02921bafbc066490a556d89133908e.
  The archive itself was obtained and hashed. All eleven inherited modules
  were compared byte-for-byte, including the renamed verifier; the inherited
  upstream source manifest also agrees byte-for-byte.
- O1: make_tables.py now compares exact regenerated table bytes by default,
  rejects optimized Python execution, and applies the same 27,500,000,000-byte
  address-space limit as the other entry scripts. --write-evidence explicitly
  enables writing. verify.py validates supplied evidence without reserializing
  it; the documentation now makes this distinction explicit.
- The English PDF is rebuilt with final-release headers. The manuscript and
  registration wording contain no product attribution. Delivery provenance
  metadata is separate from the manuscript; see CHECKS.txt for the actual
  delivered PDF inspection. No claim of metadata-free delivery is made.
- A Linux/WSL reproduction runner records fresh command logs, per-child memory
  measurements and unchanged evidence hashes. CHECKS.txt records the release
  checks; the received review is summarized with its limits in REVIEW.md.

No theorem beyond the draft is asserted, and no claim of independent scientific
verification or of the exact endpoint is made. Publication to Zenodo is by
Koji Okino.
