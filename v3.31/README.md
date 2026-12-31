# GST v3.31 — Final version

**Eleven Count Profiles Satisfy the Inequalities but Cannot Be Realized**  
Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149701 · ORCID 0009-0003-9273-9813

This final version contains the English manuscript, three theorems, one lemma, three figures and two directly used references. The Japanese proof is supplied only as `PROOF_ja.md`. The supplied summary of Claude review record 45 reports no new findings. Release changes update review status and add explicit execution and saved-package readback records; the mathematical statements, numerical code, finite inputs and existence certificate are unchanged from research draft 01.

## Main result

For every one of the twenty universal local path pairs of v3.30, exactly 12,645 of its 12,656 formal five-count profiles are realizable. The eleven exceptions are `(a,40-a,a-1,1,1)` for integers `15 <= a <= 25`. They would need two isolated background events; across all eight maximum-height endpoint configurations, at most one exists.

Every other profile has a construction on the same nine background intervals, using eight marks per local pair. The certificate supplies one set of component choices per profile. Exactly 10,683 profiles can be realized with all background local paths matching. The other 1,962 realizable profiles require a background path change. These numbers count aggregate profiles, not full histories or complete cut-multiplicity arrays.

## Reproduce

Use Linux or WSL, Python 3.11 or later, and a C++17 compiler named `g++`. No third-party Python modules are required for numerical verification. Keep assertions enabled: do not use Python `-O` or compile with `-DNDEBUG`. Numerical processes and their children inherit the 27,500,000,000-byte address-space ceiling. Native Windows Python lacks the required `resource` module; use WSL.

From the extracted directory:

```sh
python3 -B code/run.py
python3 -B code/run.py --rebuild
python3 -B code/run.py --rebuild --solver /path/to/v326/code/distance.py
```

Normal verification checks all witnesses, reconstructs 23,328 actual history inputs, checks the finite background classification, compares local colorings with direct diamond maps, checks the matching-path criterion, validates tables, and audits the 72 stored earlier-solver results. It does not rerun that external solver unless `--solver` is supplied. The earlier v3.26 package must retain its code and data directories. `--rebuild` regenerates all 227,626 certificate bytes in a temporary directory and compares them exactly. Verification leaves the package unchanged unless an explicit `--metrics` output path is supplied.

## Construct a history

The five positional arguments are `a b c e f`. The default local pair is the representative interval `571 -> 497`, paths 2 and 139.

```sh
python3 -B code/realize.py 14 22 14 5 0 --out history.json
python3 -B code/realize.py 14 22 14 5 0 --matching
python3 -B code/realize.py 20 20 19 1 1
python3 -B code/realize.py 20 21 20 0 0 --matching --out balanced.json
python3 -B code/realize.py 14 22 14 5 0 --pair 443 2 373 --out long.json
```

The first returns actual histories with K=488 and distance 659 in every rule system. The second reports that matching background paths are impossible for that profile. The third reports structural impossibility, without assigning a fictitious history or distance. `--out` writes the original v3.26 distance-query format. Without it, the JSON response contains the history and classification. Malformed nonnegative-integer inputs fail assertions; profiles outside the formal inequality domain receive a separate status.

The constructor provides a deterministic realization, not a minimum-change realization. A general certificate witness can change background paths even when another realization of its profile has matching paths. Use `--matching` when matching paths are required. A profile alone does not determine the distance.

## Files and dependency boundaries

- `paper.tex`, `GST_v3.31_EN.pdf`: English paper.
- `PROOF_ja.md`: Japanese proof; no Japanese PDF is supplied.
- `ZENODO.md`: title, description, keywords and directly used references.
- `REVIEW.md`: review record 45 summary, attribution, limitations and the follow-up checklist.
- `VALIDATION.md`: executed checks, resource measurements and reference R1 closure.
- `results/release_run.log`, `release_metrics.json`: fresh complete regeneration and solver run.
- `results/readback_run.log`, `readback_metrics.json`, `readback.json`: fresh-extraction computation and the exact checked input identities.
- `results/draft01_*`: preserved drafting-side execution/PDF records, not fresh-run evidence.
- `FORMAT.md`: certificate specification and verification contract.
- `data/origin.json`: identities of the final v3.30 source ZIP/PDF and all inherited files.
- `data/witnesses.bin`: 12,645 existence witnesses, 227,626 bytes.
- `data/components.txt`: deterministic component-option contribution table.
- `results/profiles.csv`: all 12,656 profiles and their two realization classifications.
- `results/verification.json`: background endpoints, component types and count tables.
- `examples/histories.json`: 36 explicit actual-history inputs.
- `examples/impossible_profiles.json`: eleven profiles without histories.
- `code/model.py`, `fixed.py`, `verify.py`, `generate.cpp`: new model, matching-path criterion, witness verifier and generator.
- `code/realize.py`, `examples.py`, `run.py`, `document_check.py`: constructor, solver comparisons, orchestration and document checks.
- `code/base.py`, `cuts.py`, `floors.py`, `graphs.py`, `query.py`: unchanged inherited support and classifier. The new model memoizes unchanged interval-representation functions for repeated queries.
- `SHA256SUMS.txt`: every other package member, including the delivered English PDF.

The proof uses the event representation of v3.26 and the universal-placement theorem of v3.30. This package does not repeat the latter's arbitrary-walk closure proof or all earlier global gap bounds. The verifier does not assume the witness generator is correct. A failed search is not used to prove the eleven exclusions; their obstruction is structural.

## PDF build

With a normal TeX Live installation including `mathpazo`, `helvet`, `microtype`, `tikz` and `hyperref`:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
```

The distributed PDF may contain delivery provenance metadata. Recompilation is not expected to reproduce that metadata byte for byte. The manifest records the delivered bytes.

## Final placement and follow-up

Copy the final ZIP and English PDF to both `L: ...\V3\v3.31\` and `G:\マイドライブ\AI\V3\v3.31\`, extract the package, then read back and compare SHA-256 hashes and all manifest entries. This release does not claim access to those drives. Files over 400 MB must remain on the PC side only. The author performs the Zenodo upload. Claude can use REVIEW.md and the execution/readback records for supplement 01.

The internal readback record identifies a saved candidate archive and its checked computational inputs. The final seal adds those receipts and updates documentation/manifest only. Its numerical code, inputs, expected results, manuscript and PDF are the same bytes checked in the readback. The receipt does not contain a self-referential hash of the final ZIP.
