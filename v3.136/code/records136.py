"""Inputs to the exact projections. Ascending coefficients for univariates."""
from pathlib import Path
import json
import one135 as base
from flint import fmpz_poly
root = Path(__file__).resolve().parents[1]
data = root / 'data'
def curve(name):
    records = json.loads((data / (name + '.json')).read_text('ascii'))
    p = base.ring.from_dict({(0,0,i,j):a for i,j,a in records})
    assert len(records) == len(p)
    return p
def curves():
    return tuple(curve(n) for n in ('C','E','Y'))
def polynomial():
    h = fmpz_poly(json.loads((data/'H131.json').read_text('ascii')))
    assert h.degree() == 131 and h.content() == 1
    assert h.leading_coefficient() == 233570304 and h[0] == -2787055556257382400
    return h
def table(Y):
    out=[fmpz_poly() for _ in range(int(Y.degrees()[2])+1)]
    for (_,_,i,j),c in Y.terms():out[int(i)][int(j)]=c
    return out
