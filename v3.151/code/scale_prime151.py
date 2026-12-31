"""Repeat the large modular calculation using a second prime."""
import limit
from scale151 import projections, modular
D,G,H=projections()
modular(D[119],G,H,p=998244353)
