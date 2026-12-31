# Search history and optional regeneration

The starting point was the one-record repair in GST v3.16. Allowing all 19 variable positions to change leads to sets of possible reduced IDs at each position. Testing only reduced endpoints loses constraints on a common starting record. In particular, a union of required failures may force more failures. A candidate with an extra reduced choice then has the wrong shape even if its degree also occurs elsewhere.

## The final refinement

The early local search tested success and failure assumptions against a prefix-partition solver. Two additional private queries in Q4 were selected to force success on cells not forced by the shorter list. Both queries appear explicitly in the two enumerations. Compatibility and privacy are checked by scanning the active IDs. The saved 37 rules suffice for the upper bound. No assertion that this list is shortest or exhaustive is used.

The last refinement concerns Q19. With the first 36 exclusions and the other filters retained, the proposed side containing just IDs 83 and 84 survives. Success on probe 19 together with failures at 27 and 72 forces failure at 63. IDs 85 and 86 are then available too. Removing the incorrect two-choice side reduces the upper list from 1,317 to 1,225 shapes. The degree count of 158 and the maximum of 819,200 remain unchanged. Run `python3 -B discovery/compare.py` and compare `compare.log`. This is a reconstruction of that step with the final enumeration code.

## Optional searches

The following commands are run from the archive root with Python assertions enabled. The solver searches use python-sat 1.9.dev27 and CaDiCaL 1.9.5 through PySAT [6]. The proof conversion also uses g++ with C++17. Choose a fresh destination for the proof.

```bash
python3 -B discovery/test_rules.py
python3 -B discovery/witness_search.py > fresh-labels.json
python3 -B discovery/prove.py fresh-proof
```

The first command checks each prescribed pair of assumptions separately. See `test_rules.log`. The second searches for new assignments with precisely the failures of the 33 additional records. It does not require the solver to return the same labels. The run in `alternative_labels.json` found a different assignment for every case. The command `python3 -B code/check_search.py` checks those 33 saved alternatives without a solver, using the actual labels and all 222 dictionary entries.

The third command builds the joint counterexample formula, requests a proof, converts the trace to ordered unit propagation hints with the inherited C++ program and verifies the result. The original run produced 284,401 raw lines. Conversion checked 92,133 additions and kept 39,924 of them. See `generation.log` and `generation.json`. The delivery includes the retained proof in `proofs/exclusions.json` at the archive root. Fresh runs may produce different valid proofs or timings.

No solver search outcome is needed as an unverified premise. The main proof checker reconstructs the formula and checks each retained addition. The lower bound follows from explicit injections and hitting-set checks. These files preserve the inputs and decisive comparisons for replication. They are not a transcript of every exploratory attempt.
