# GST v3.32 — Final version

**One Fixed Background Record Suffices for Every Realizable Count Profile**  
Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149712 · ORCID 0009-0003-9273-9813

This final version contains two theorems, two lemmas, three figures and one direct mathematical reference. The English PDF is the standalone paper. The Japanese proof is supplied only as PROOF_ja.md; there is no Japanese PDF. The supplied report of review record 46 contains no mathematical findings. The finalization reruns the distributed checks, both certificate reconstructions and saved-package recomputation; REVIEW.md distinguishes the supplied review report from executions performed during finalization.

## Main results

- Of 12,656 formal profiles, the minimum number of changed background records is zero for 10,683, one for 1,962, and undefined because of impossibility for eleven.
- The same record, position 3, suffices for all 1,962 profiles requiring a change, on every one of the twenty universal retained local pairs. Every other background record can use path zero in both histories.
- The possible sole-change locations are exactly {3} for 1,054 profiles, {3,7} for 593, and {3,7,15,17} for 315.
- If record 3 is the sole changed record, its lower endpoint must be 247, not 260. Canonical order relations dominate every alternative endpoint and cover all eight background configurations.

The optimum is over realizations of the five aggregate counts. It does not fix a supplied history, full cut assignment or distance. A claim that record 3 is forced applies to one-change realizations, not automatically to histories with two or more changed records. The retained nongraded record is position 6 and is not counted as a background change.

## Reproduce

Use Linux or WSL, Python 3.11 or later, and a C++17 compiler named g++. No third-party Python modules are needed for numerical verification. Native Windows Python lacks the required resource module; use WSL. Keep assertions enabled: do not use Python -O or compile with -DNDEBUG. Numerical processes and their children inherit the 27,500,000,000-byte address-space ceiling.

From the extracted directory:

```sh
python3 -B code/run.py
python3 -B code/run.py --rebuild
python3 -B code/run.py --rebuild --metrics /outside/package/metrics.json
```

The standard run checks all finite local orders, profile classifications, certificates, actual histories, sample inputs, tables and metadata. It separately recomputes all 17,658 single-change location decisions and all 1,962 alternate-endpoint exclusions. It reconstructs 10,683 matching histories and 3,500 location witnesses, giving 14,183 main classifier calls, and additionally rebuilds 28 stored examples. Those examples cover all twenty retained local pairs and every allowed record for three representatives.

With --rebuild, the nine-stage C++ program reproduces the complete CSV, the minimum-cost certificate and all frontier sizes exactly. The location certificate is separately regenerated from the subset-sum criterion. Normal execution does not modify the package; --metrics writes only to the explicit requested path. Measured resources and saved-package recomputation are in VALIDATION.md.

## Construct a minimum-change realization

The five positional arguments are a b c e f. The default retained pair is 571 -> 497, local paths 2 and 139. Record 3 is the default change location when a change is required.

```sh
python3 -B code/realize.py 14 22 14 5 0 --out history.json
python3 -B code/realize.py 14 22 14 5 0 --record 17
python3 -B code/realize.py 14 26 14 1 0 --record 7
python3 -B code/realize.py 20 21 20 0 0
python3 -B code/realize.py 20 20 19 1 1
python3 -B code/realize.py 14 22 14 5 0 --pair 443 2 373
```

The first returns a realization with exactly record 3 changed. The second uses record 17 alone. The third reports that record 7 is not an available sole-change location. The fourth returns a zero-change realization, regardless of the preferred --record value. The fifth reports structural impossibility. An unavailable requested record does not silently switch to another record. Outside-domain counts and local pairs receive distinct statuses. The --out file uses the inherited actual-history input format.

The inherited classifier also reports the distance associated with the constructed histories. No fresh older-version distance-solver run is claimed here; the new optimization and checks concern background path changes.

## Package contents

- paper.tex and GST_v3.32_EN.pdf: English manuscript and rendered paper.
- PROOF_ja.md: Japanese proof only.
- ZENODO.md: title, description, keywords and the direct reference.
- REVIEW.md: review record 46 summary, finalization changes and evidence boundaries.
- FORMAT.md: binary certificate specification and local-option ordering.
- VALIDATION.md: executed checks, resources, PDF checks and saved-package readback scope.
- code/records.py: record options, canonical domination, subset-sum test and constructions.
- code/generate.cpp: separate minimum-cost convolution and single-change masks.
- code/verify.py: complete certificate coverage, local direct maps, location decisions and actual-history checks.
- code/realize.py, examples.py, run.py, document_check.py: user constructor, samples, reproduction and document validation.
- code/base.py, cuts.py, floors.py, graphs.py, query.py, model.py, fixed.py: unchanged support from final v3.31, including its exact classifier and event-poset model.
- data/origin.json: final v3.31 source ZIP/PDF identities and fourteen inherited-file digests.
- data/record_options.json and record_options.txt: local options, with witnesses reconstructed from the finite posets.
- data/minimum_witnesses.bin: 12,645 minimum-cost option tuples, 290,851 bytes.
- data/location_witnesses.bin: all 3,500 positive profile/location witnesses, 49,016 bytes.
- data/v331_profiles.csv: the previous classification, checked against the newly computed zero/one/impossible results.
- results/profiles.csv: all 12,656 profiles, exact minimum and single-change location mask.
- results/verification.json and generation.log: exact finite classifications and all nine frontier sizes.
- results/finalization.json: input identities, editorial changes and unchanged numerical files.
- results/rebuild.log and rebuild_metrics.json: executed full verification/regeneration.
- results/readback.json, readback_run.log and readback_metrics.json: saved-candidate extraction and recomputation with exact checked input identities.
- examples/histories.json: 28 actual-history examples.
- SHA256SUMS.txt: every other archive member, including the delivered English PDF.

Only v3.31 is cited as a direct mathematical dependency. Earlier results and input data are inherited through that final package. This version does not repeat all earlier global gap proofs. The two global computations share local data; their agreement is not described as external independent verification.

## PDF build

With TeX Live including mathpazo, helvet, microtype, tikz and hyperref:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
```

Delivery provenance metadata can change the PDF bytes without changing its pages. SHA256SUMS.txt records the delivered bytes; recompilation is not expected to reproduce that metadata.

## Final placement and readback

Copy GST_v3.32.zip and GST_v3.32_EN.pdf to both `L: ...\V3\v3.32\` and `G:\マイドライブ\AI\V3\v3.32\`. Extract the final ZIP in a separate directory, then read back and compare SHA-256, every manifest entry and the standalone/archive PDF identity. Keep `work\draft01\` unchanged for the review trail. Request addendum 01 against the final files. Files above 400 MB remain on the PC side only. The author performs the Zenodo upload.

The readback receipt names a saved candidate and its immutable checked inputs. The final archive seal adds receipts and updates validation/manifest only. It does not contain a self-referential hash of its own final ZIP. L:/G: placement is a user-side step, not an access performed by this finalization session.
