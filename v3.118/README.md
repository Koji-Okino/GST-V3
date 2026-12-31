# Generative Structural Theory v3.118

**Final distribution** · 23 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25492486

## Reading guide

GST_v3.118_EN.pdf is the 16-page English preprint. The source is paper.tex. PROOF_ja.md gives the Japanese proof. Both texts contain seven sections and the same 36 numbered displays. ZENODO.md contains the registration fields. REVIEW.md describes the additional checks and their scope.

Theorem 1 concerns the open scheme for the split degrees in (2), with repeated roots allowed. Its length is at most 47,556. Theorem 2 weights points by tangent dimension. Theorem 3 excludes fixed points of reflection. Theorem 4 gives one polynomial root per reduced orbit, at most 23,778 in total. The actual polynomial and the existence of a real solution remain undetermined.

## Reproduction

Extract the ZIP into an empty directory. Start there with Python 3.10 or later and assertions enabled. The recorded runs used Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5 and PyMuPDF 1.26.6. Use the recorded renderer for the page digests. Run jobs sequentially with total computation memory below 27,500,000,000 bytes. The Python entry points use a per-process address-space limit on systems supporting RLIMIT_AS and respect a lower inherited ceiling. The operating system must enforce any aggregate limit.

~~~text
python3 -B code/manifest.py ../GST_v3.118_distribution.zip
python3 -B code/replay.py
python3 -B code/controls118.py
python3 -B code/pdf_check.py
python3 -B code/rebuild.py ../build118_new
python3 -B code/pdf_check.py ../build118_new
~~~

The argument to manifest.py is optional. Omit it for an extracted-tree check. For a direct comparison with the preceding releases, give replay.py the directory containing GST_v3.116_distribution.zip and GST_v3.117_distribution.zip. Without that argument, replay.py checks the 39 members against data/source_sha256.txt. Both modes regenerate the tables in temporary storage and compare the 19 jobs with the recorded logs. The run may take several minutes. Avoid running cases116.py directly inside an existing extraction. The controls use private copies, reject 24 mutations and reproduce the logs of the 11 affected programs after restoration.

## What the programs check

| Files in code | Role |
|---|---|
| cases116.py, join116.py, section4_check.py, algebra116.py | Construct the joint assignments, check admissibility, exclusions and surviving rays |
| common116.py, index117.py | Select the 154 common poles and check their 87 classes |
| pole117.py, normalize117.py, nine117.py, last117.py | Check local reductions, polynomial obstructions and the last elimination |
| degree117.py, degree112.py | Measure the two residual contributions and replay the earlier dimension tests |
| splits118.py, support118.py | Check full congruences, plane directions, contact capacities and successive removal of constant factors |
| graph118.py, obstruction118.py | Reconstruct the graph identities and recalculate the exceptional equations and weights |
| reflection118.py, arithmetic118.py | Prove the two rational ideal memberships and check the numerical bounds and a trace example |
| documents.py | Check the paired displays, status, metadata, references and source digests |

Logs inherited from earlier versions may show earlier bounds. The new numerical bound is in results/arithmetic118.log. The five-root polynomial in that log is a separate example. The mathematical justification of proper intersections and local orders appears in the paper and its references.

## PDF checks

Use pdfLaTeX with the packages in paper.tex, English hyphenation and scalable font maps for the listed fonts. Each rebuild runs two passes in each of two clean directories with fixed time and shell escape disabled. Use a fresh destination. The distribution PDF and the typeset original are recorded separately in results/pdf_check.json. The strict comparison checks both new builds against each other, the recorded TeX output digest, extracted text and all RGB pixels rendered at 100 dpi. A different TeX installation may yield different bytes. To test visual equivalence separately, run

~~~text
python3 -B code/pdf_check.py --visual ../build118_new
~~~

This mode reports differences in the binary digests. It still requires identical fresh builds and matching text and page pixels.
