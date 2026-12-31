"""Eliminate n directly over Z[v], with no interpolation or point evaluation.

Reuse the endpoint definitions and the two direction minors from scale148.
Compare the four integer coefficient lists with the digests in scale149.
"""
import limit
from scale148 import u, v, m, n, exact, chart, calc, Kbuild, coeff, minors
from scale149 import bidegree, rows, check_digest


def pseudo_remainder(f, g):
    """Return lc(g)^(deg f-deg g+1) times the ordinary remainder in n.

    Lists have ascending n-powers and coefficients in Z[v]. Each step
    cancels the top slot, multiplying by lc(g) even if that slot is zero.
    """
    assert len(f) >= len(g) > 1 and f[-1] and g[-1]
    for shift in range(len(f)-len(g),-1,-1):
        top = f[-1]
        f = [z*g[-1] for z in f[:-1]]
        for j in range(len(g)-1):
            f[shift+j] -= top*g[j]
    assert len(f) == len(g)-1 and f[-1]
    return f


def direct(D, G):
    """Compute Res_n(D,G) by exact scaled polynomial remainders.

    Over Q(v), initially deg A = a < b = deg B, e = b-a+1.
    Put R = prem(B,A), s = lc(A)^e. All drops by one are checked.
    Evaluating B at the a roots of A gives
        Res(A,B) = Res(A,R) / s^(a-1).
    In the loop, for deg A = j and deg R = j-1,
        Res(A,R) = Res(R,prem(A,R)) / lc(R)^(2(j-2)).
    Swapping these consecutive degrees has positive sign. Replacing
    prem(A,R) by prem(A,R)/s cancels s^(j-1) from the invariant.
    The new s is lc(R)^2. At j=1 the last remainder is the resultant.
    """
    A, B = rows(D), rows(G)
    a, b = len(A)-1, len(B)-1
    assert 0 < a < b
    R = pseudo_remainder(B,A)
    s = A[-1]**(b-a+1)
    while len(R) > 1:
        W = pseudo_remainder(A,R)
        T = [z//s for z in W]
        assert all(w == s*t for w,t in zip(W,T,strict=True))
        A, R, s = R, T, R[-1]**2
    assert len(A) == 2 and len(R) == 1
    return R[0]


def main():
    one = 0*u+1
    X, _, Y, Qv = chart(one,v,m,n)
    F = exact(coeff(calc(one,v,m,n)[0],0),5*one)
    k, l = [exact(f,F) for f in Kbuild(one,v,m,n)[:2]]
    V0,W0 = [exact(z,X*Y*v**2*(m-1)) for z in minors(one,v,m,n)]
    G = exact(k.resultant(V0,2),Qv**3)
    H = exact(k.resultant(W0,2),Qv**2)
    A = {bidegree(g):g for g,i in k.resultant(l,2).factor()[1]}
    for D,expected in [(A[12,3],(441,397,24)), (A[37,14],(1476,1330,82))]:
        R,S = direct(D,G),direct(D,H)
        assert (R.degree(),S.degree(),R.gcd(S).degree()) == expected
        check_digest(R)
        check_digest(S)
    print('Four direct resultants over Z[v] match all coefficient digests.')


if __name__ == '__main__':
    main()
