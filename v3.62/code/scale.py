"""Four supplementary 110-bit point codes for the finite scales in Section 4."""
import check
from flint import arb
for d,j,k0,k1,n in [
    (10000,20758184,272191470077718980644537622965833,272191472277203266454541614139876,21576),
    (100000,1404597981,254712839520581204218598890765355,254712839551344158018598867345636,18763)
]:
    a,b,r0 = check.bounds(j-1,d,k0,110)
    c,e,r1 = check.bounds(j,d,k1,110)
    assert r0 and r1 and b < 1 < c
    factor = arb((2*j-1)**2)/(2*d**2)
    assert n < 10000*(c-b)*factor and 10000*(e-a)*factor < n+1
    print(f"d = {d}: {n} < 10000 (X_d + Y_d) < {n+1}")
