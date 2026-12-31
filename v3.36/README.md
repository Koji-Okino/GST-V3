# GST v3.36 — Final version

**Thirteen Profiles Require Two Background Changes When Record 3 Stays Matched**  
Koji Okino · SD Lab LLC · 15 December 2026  
DOI 10.5281/zenodo.25155695 · ORCID 0009-0003-9273-9813

## Main result

Require the two local paths at record 3 to be equal, choosing the common path freely. Minimize the sum of background local rewrite distances, allowing any number of other records to change. The minimum is 0 for 10,683 profiles, 5 for one, 10 for 314, 12 for 593 and 22 for thirteen; 1,052 profiles are impossible. At cost 22 every optimum changes exactly records 7 and 17, and those thirteen profiles cannot be realized by a single changed background record even at a higher cost. The theorem covers each of twenty retained pairs and all eight admitted endpoint configurations.

Section 2 proves the zero-cost row by inclusion and cardinality. The four preceding classes of exclusions from matching contain 1,045, 7, 920 and 1 profiles. The remaining 10,683 profiles are exactly the matching class of GST v3.35. The verifier checks this identity for every profile by four-group capacities and by subset sums.

The objective excludes retained-record rewrites and exchanges between distinct records. The two histories may be constructed afresh with any common record-3 path.

## Reproduce

Use Python 3.11 or later and g++ with C++17 under Linux or WSL. Python numerical dependencies are standard-library only. Keep assertions enabled: no Python -O and no -DNDEBUG. All numerical processes and children enforce the 27,500,000,000-byte address-space ceiling.

```sh
python3 -B code/run.py
python3 -B code/run.py --rebuild
python3 -B code/run.py --rebuild --metrics ../metrics336.json
```

The full run checks the zero-cost complement, inherited identities, twelve exact local rule graphs, 1,226 local contribution rows, all 12,656 profile values and support families, 145 exceptional-profile counts, 922 witnesses, 147,520 positive-cost histories, 10,683 matching histories and sixteen saved examples. Generated proof files are compared byte for byte. With --rebuild, C++ independently enumerates palettes, capacity assignments and all summed local states with no cost cutoff. Package files are unchanged; only an explicitly selected external metrics file is written.

For the finite tables without the history sweep:

```sh
python3 -B code/verify.py --proof-only
```

This shorter command does not replace the full reproduction run.

## Decide and construct

The five arguments are a b c e f. Support 1 means {7}, 2 means {17}, 3 means {7,17}, and 0 means no change. The default retained pair is (497,2,139).

```sh
python3 -B code/restricted.py 17 19 14 5 3 --support 3
python3 -B code/restricted.py 21 14 14 5 7 --support 1
python3 -B code/restricted.py 21 14 14 5 7 --support 2
python3 -B code/restricted.py 17 19 14 5 3 --endpoints 260 73 282 --out history.json
python3 -B code/restricted.py 17 19 14 5 3 --support 1
python3 -B code/restricted.py 17 21 14 3 3
```

The fifth command rejects a nonoptimal requested support. It does not silently select another support, nor generally decide the feasibility of every higher-cost realization with that support. The sixth profile is impossible under the matched-record restriction. All eight endpoint triples and all twenty retained pairs are accepted.

## Files

- paper.tex and GST_v3.36_EN.pdf: English manuscript and source.
- PROOF_ja.md: Japanese proof; the only Japanese-language document. No Japanese PDF is included.
- ZENODO.md: title, five description paragraphs, six keywords and sole direct reference.
- REVIEW.md, FORMAT.md and VALIDATION.md: proof checks, exact formats and executed scope.
- code/restricted.py: closed decision rule, optimal-support witnesses, constructions and exceptional scenarios.
- code/verify.py, run.py and document_check.py: finite proof, actual histories, reproduction and document checks.
- code/independent.cpp and rebuild.py: separate palette enumeration, direct capacities and unrestricted min-plus optimization, tracking every optimal support.
- Other code and original data files: inherited support from v3.35; identities are in data/origin_v335.json. Older version labels identify provenance. Their standalone commands are not the v3.36 reproduction entry point.
- code/v335_verify.py: exact inherited v3.35 verifier, renamed; only its endpoint_checks function is used here. Its older full history sweep is not rerun.
- data/restricted_witnesses.bin: 922 complete profile/support witnesses, 14,768 bytes.
- results/classification.csv and classification_summary.json: every formal profile, exact cost/support family and expected check counts.
- results/thirteen_profiles.csv and effective_blocks.json: the thirteen two-change profiles and structural block sizes.
- results/special_scenarios.csv: all 145 exceptional-profile counts and 1,807 kernel counts.
- results/local_options.csv, local_graphs.json and dp_stages.csv: local proof inputs and independent full-state sweep sizes.
- examples/histories.json: sixteen complete request/result examples.
- results/readback.json, readback_metrics.json, readback_run.log and pdf_check.json: saved-input execution and PDF checks.
- SHA256SUMS.txt: every other archive member, including the delivered PDF.

## PDF build

Use TeX Live with mathpazo, courier, helvet, microtype, tikz and hyperref:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -halt-on-error -interaction=nonstopmode paper.tex
```

Courier ligatures are disabled so inline options retain two ASCII hyphens. Recompilation may change PDF metadata. The standalone delivered PDF and the archived PDF have identical bytes.

## Integrity

From the extracted directory, run `sha256sum -c SHA256SUMS.txt`. The manifest covers every member except itself. The PDF issued separately is identical to the PDF inside the ZIP. The reproduction log and metrics refer to the saved test inputs identified in results/readback.json. The manifest covers those receipts as well.
