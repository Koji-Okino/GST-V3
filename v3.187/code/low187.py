"""Three centered tests at r=pH, with the other generator indeterminate."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import comb, gcd
from functools import cache
from flint import fmpz_poly as Poly


def evaluate(H,p):
    M = Poly([0,1])
    r, s, N = p*H, H+M, H*M
    @cache
    def f(p):
        if not p:
            return Poly([1])
        j, rest = p[0]-1, p[1:]
        if not j:
            return (r-sum(rest))*f(rest)
        def val(a):
            return f(tuple(sorted(a)))
        return ((N+r-j*s)*val(rest+(j,))
                + N*sum(val(rest+(i,j-i)) for i in range(1,j))
                - sum(i*val(rest[:h]+rest[h+1:]+(i+j,))
                      for h,i in enumerate(rest)))

    @cache
    def center(p):
        # Expand each P_i in M_1,...,M_i. A power of M_1 fills
        # all unused weight up to r.
        if not p:
            return {():1}
        k = p[-1]
        z = {}
        for v,c in center(p[:-1]).items():
            for i in range(k+1):
                new = tuple(sorted(v+((i,) if i>=2 else ())))
                z[new] = z.get(new,0)+c*(-1)**(k-i)*comb(k,i)
        return {u:v for u,v in z.items() if v}

    def test(p):
        return sum(c*f((1,)*(r-sum(v))+v) for v,c in center(p).items())

    def row(p):
        assert sum(p) == r-3
        return [test(p+w) for w in [(),(2,),(3,)]]

    extra = (3,) if r%2==0 else ()
    n = (r-3-sum(extra))//2
    a,b,c = row((2,)*n+extra)
    d,e,f0 = row((2,)*(n-2)+extra+(4,))
    g,h,i = row((2,)*(n-3)+extra+(3,3))
    det = a*(e*i-f0*h)-b*(d*i-f0*g)+c*(d*h-e*g)
    center.cache_clear()
    f.cache_clear()
    return det



if __name__=='__main__':
    print('e i degree roots from 15 on')
    for e in range(5,15):
        for i in range(4,14):
            if e*i>44:
                continue
            d=evaluate(e,i)
            assert d
            roots=sorted(int(m) for m,b in d.roots() if m>=15)
            print(e,i,d.degree(),*roots,flush=True)
            for m in roots:
                assert gcd(e,m)>1 or e*m-(i+1)*e-m<=m, (e,i,m)
