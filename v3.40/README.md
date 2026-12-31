# GST v3.40 — Every 84-Move Geodesic Reaches Cost 42 Exactly Three Times
Koji Okino, SD Lab LLC · 15 December 2026 · DOI 10.5281/zenodo.25192980

Extract to an empty directory. On Linux or WSL, use Python 3.11+ with assertions enabled. No network or third-party packages are needed.

    sha256sum -c SHA256SUMS.txt
    python3 -B code/verify.py
    python3 -B code/masks.py
    python3 -B code/examples.py

All scripts cap address space at 27,500,000,000 bytes. In a separate working copy only, --write on verify.py or examples.py regenerates the corresponding expected files. Build paper.tex twice with pdfLaTeX (TeX Live with mathpazo, microtype, helvet, courier and TikZ). Use -jobname=GST_v3.40_EN. PDF metadata may vary.

## Inputs and scope

data/posets.txt is copied from GST_v3.39.zip (SHA-256 5ac9a9d0dbf8e65c1c9e93f5847c8a42cc8026c21f4ad9945ce1e4fcf5dec331). The first line counts blocks. Headers give record, upper and lower endpoint, event count, precedence count and canonical flag. Each following pair is an order constraint. Only 7, 15 and 17 are needed for grid sizes. The pattern criterion and distance theorem are inherited from v3.38 and v3.39. Neither paper is reproduced here.

## Output conventions

- signs.json gives allowed sign edges and both simple arcs. The symbol 0 denotes absence of a block sign.
- words_*.csv gives the binary word, inversion count k, the two shortest sorting counts and the activation count A. The optional hook product in verify.py is a numerical cross-check only. The proof and primary calculation use neighbor recurrences.
- counts.csv gives N, the number attaining the timewise lower curve of their respective schedule (both schedules combined), and the frequency of N among ordered endpoint pairs in one fixed setting. Use integer arithmetic for these large values.
- area.csv gives coefficients of P7, P17 and their product by half-excess j. Divide product by its column sum to obtain probabilities. The final column is the sum of all 85 vertex costs. lower_12 and lower_10 refer to the first reversal's grid size.
- examples/ shows component words at 7, 15 and 17. Take the increasing event order within each component in data/posets.txt and the first component as A. All other records stay matched and fixed. Each row is a vertex. The two schedules share the same endpoints. The 17-first route uses negative activation. These are projected walks, with no choice of cuts or complete interleavings recorded.
- summary.json gives exact aggregate counts. In that file route_minimal_total counts all walks attaining their schedule's pointwise minimum summed over ordered endpoints. The leading coefficient is before activation and schedule factors.
- PROOF_ja.md is the Japanese proof. REVIEW.md lists verification questions. ZENODO.md gives registration metadata.

## PDF comparison

The build log reports the pdfLaTeX output. The distributed PDF includes a C2PA manifest added after compilation. See results/pdf_check.json for both file sizes and hashes. All six pages gave identical extracted text and RGB pixels at 100 dpi in PyMuPDF before and after this step.
