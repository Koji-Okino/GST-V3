"""Test the degree assumptions of v3.113 (24)-(26) on individual tuples."""
import limit

LABELS = 'ABFHIJLNOQZPSWV'
SWAP = str.maketrans('ABHJILNOQPZSWV','BAJHLIONPQSZVW')
DEG = {x: 1 + int(x in 'FHIJLNO') for x in LABELS}
# Each dictionary lists upper bounds for the degrees after scaling.
# Construct the limits directly from the polynomial templates.
BASE = {x: int(x in 'FHIJLNOZS') for x in LABELS}
LIMITS = {38: BASE,
          43: dict(BASE,F=0,W=1,V=1),
          52: dict(BASE,H=2,J=2,I=0,L=0,W=1,V=1),
          47: dict(BASE,F=2,H=2,J=2,Q=1,P=1),
          40: dict(BASE,A=1,L=2,P=1,V=1,Z=0)}
assert LABELS.translate(SWAP) == 'BAFJLHIONPSQZVW'
assert LABELS.translate(SWAP).translate(SWAP) == LABELS

def check_template(case, delta):
    # A stationary singleton contributes no multiplicity at infinity.
    # In the stationary N case the fixed root stays finite.
    assert all(x in delta and 0 <= delta[x] <= DEG[x] for x in LABELS)
    if case == '40R':
        delta = {x: delta[x.translate(SWAP)] for x in LABELS}
        case = 40
    case = int(case)
    degrees = {x: DEG[x]-delta[x] for x in LABELS}
    assert all(degrees[x] <= LIMITS[case][x] for x in LABELS)
    if case == 43:
        assert degrees['O'] == 1
    if case in (52,47):
        assert degrees['N'] == 1
    if case == 47:
        assert degrees['F'] == 2
        assert max(sum(degrees[x] for x in triple) for triple in ('AIO','BLN')) <= 2
    # Cases 38 and 40 contradict nonvanishing at 1. The other targets
    # contradict the exact degrees above. See reductions.py for the identities.
    return case
