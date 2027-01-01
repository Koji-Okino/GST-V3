# Literature and claim scope

The GST model and classification hypotheses are inherited from v3.0 through
v3.8, as cited in the paper and ZENODO.md. The exact prefix criterion and the
finite-trace verifier originate in v3.7 and are inherited through v3.8.
SOURCES.csv identifies the actual v3.8 archive and each inherited module.

The v3.8 all-ring positive bound uses classical two-laminar balancing. Its
background references are retained in the bibliography; no new general
balancing theorem or literature-wide priority claim is made here. The new
claims concern the specified GST cells, the sharp threshold at storage 62/63,
and the conditional seven-bit cost of preserving their optimal short reads.

The matching proof of v3.8 is not re-proved or claimed as a new result. The
Nash-Williams original article has not been newly inspected for this release.
The Asano et al. two-laminar rounding result is background, not a runtime
bound for the finite enumerative implementation here. Full bibliographic
entries and DOI links are in ZENODO.md and the English paper.

Exploratory SAT searches were used to inspect other finite parameters, but
all delivered positive witnesses and the complete negative trace are generated
by the included exact prefix search and verified without a SAT dependency.
Timeouts and interrupted exploratory runs yield no impossibility conclusion.
