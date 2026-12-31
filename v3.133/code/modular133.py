"""Supplementary check of the nine rows in two finite characteristics.

All objects are constructed here from the defining quadratics. Neither
the characteristic-zero verifier nor its intermediate outputs are read.
"""
import limit
from math import comb
from flint import nmod_mat, nmod_mpoly_ctx


def quotient(A, B):
    out, rem = divmod(A, B)
    assert not rem
    return out


def coefficient_list(A, bound):
    # Extract the last variable, projecting to a fresh coefficient ring.
    ctx = A.context()
    target = nmod_mpoly_ctx.get(ctx.names()[:-1], ctx.modulus())
    data = [{} for _ in range(bound + 1)]
    for ex, c in A.terms():
        data[int(ex[-1])][tuple(map(int, ex[:-1]))] = int(c)
    return [target.from_dict(row) for row in data]


def rows_at_prime(p):
    ring = nmod_mpoly_ctx.get(('t', 'w', 'R', 'z'), p)
    t,w,R,z = ring.gens()
    J,K = (t-1)**2, (w-1)**2
    P,Q = R+t*(2-t*w), 1+R*w*(2-t*w)
    D,S = P+R*Q, Q+P*z
    C = P*Q*((2-t)+(2-w)*z)
    U = C-P*S+t*(t-1)*D
    V = C-Q*S+w*(w-1)*D*z
    a = J*((1+t)*D-C)+U
    b = K*((1+w)*D*z-C)+V
    F = a*a-4*t**2*D*J*U
    G = b*b-4*w**2*D*K*z*V
    H = K*R*z*U-J*V
    L = K*z*(2*U-w*a)+J*(2*V-t*b)+J*K*(2*z*(t+w)*D-S*(P+Q*z))

    # With ascending z-coefficients let c be H cross L.
    # Then Res(H,L) = c[1]^2-c[0]*c[2].
    u,v,h,l = [coefficient_list(Y, 2) for Y in (F,G,H,L)]
    c = [h[i-2]*l[i-1]-l[i-2]*h[i-1] for i in range(3)]
    nums = [sum(x*y for x,y in zip(row, c)) for row in (u,v)]
    nums.append(c[1]**2-c[0]*c[2])
    m = t*w-1
    den = (P*J*K*m*m*(t-1), Q*J*K*m*m*(w-1), m*P*Q*J**2*K**2)
    rows = []
    for X,Y in zip(nums, den):
        octic = quotient(X, coefficient_list(Y, 0)[0])
        assert octic.degrees()[-1] == 8
        row = coefficient_list(octic, 8)
        zero = 0*row[0]
        rows.extend(([zero]*i+row+[zero]*(2-i) for i in range(3)))
    return rows


def minor(rows, cols):
    # Laplace expansion, retaining every lower-order minor only once.
    current = {0: rows[0][0]**0}
    for row in rows:
        updated = {}
        for mask, partial in current.items():
            for j, k in enumerate(cols):
                if mask & (1 << j):
                    continue
                sign = (-1)**((mask >> (j+1)).bit_count())
                nxt = mask | (1 << j)
                updated[nxt] = updated.get(nxt, 0) + sign*partial*row[k]
        current = updated
    return current[511]


def symmetric(A):
    # Triangular conversion by subtracting s^(i-j)*d^j with leading term t^i*w^j.
    p = A.context().modulus()
    data = {tuple(map(int, key)): int(v) for key,v in A.terms()}
    out = {}
    size = int(A.total_degree())
    for i in range(size, -1, -1):
        for j in range(min(i, size-i)+1):
            c = data.get((i,j), 0)
            if c:
                out[i-j,j] = c
                for k in range(i-j+1):
                    idx = (i-k,j+k)
                    data[idx] = (data.get(idx, 0)-c*comb(i-j,k)) % p
    assert not any(data.values())
    return nmod_mpoly_ctx.get(('s','d'), p).from_dict(out)


def verify(p):
    rows = rows_at_prime(p)
    t,w = rows[0][0].context().gens()
    flip = lambda Y: Y.compose(w,t)
    assert [[flip(x) for x in row[::-1]] for row in rows] == [
        rows[i] for i in (5,4,3,2,1,0,8,7,6)]
    M = [[int(v(3,7)) for v in row] for row in rows]
    assert nmod_mat(M,p).rank() == 9
    d0=t*w
    q,n = d0-2,d0**2-3*d0+1
    common=t**2*(t-1)**5*(w-1)**3*(d0-1)*q*n**8
    divs = [common*w**2*(w-1)**2*q]*2+[common]
    parts = []
    for omit,den in zip([(4,5),(3,4),(5,10)],divs):
        idx = [k for k in range(11) if k not in omit]
        det = minor(rows,idx)
        numeric = nmod_mat([[row[k] for k in idx] for row in M],p)
        assert int(det(3,7)) == int(numeric.det())
        parts.append(quotient(det,den))
    A0,B0,C0 = parts
    A,C,E = [symmetric(quotient(Y-flip(Y),t-w)) for Y in parts]
    B = symmetric(A0+flip(A0))
    assert [Y.degrees() for Y in (A,B,C,E)] == [(44,73),(45,74),(46,73),(46,80)]
    s,d=A.context().gens()
    U,V = [A.resultant(Y,'s') for Y in (B,C)]
    assert (U.degrees(),V.degrees()) == ((0,4965),(0,5096))
    G = U.gcd(V)
    r = (d-3)*(d*d-d-1)*(2*d**3-6*d**2+4*d-1)
    k,l=2*d-3,d*d-d+1
    J=16*d**9-288*d**8+2164*d**7-8888*d**6+21860*d**5-33128*d**4+30620*d**3-16369*d**2+4421*d-421
    candidate=d**17*(d-1)**401*(d-2)**198*(d*d-3*d+1)**228*(d-4)*r*k**2*l**4*J**3
    assert G*(2*2*16**3*2)==candidate and G.degrees()==(0,1116)
    for g,shift in [(d-4,4*d**0),(r*k*l,d+1),(J,None)]:
        def adjust(Y):
            if shift is None:return Y
            val=Y.compose(shift,d)
            assert not val%g
            return quotient(Y-val,s-shift)
        proj=adjust(A).resultant(adjust(B if shift is not None else E),'s')
        assert proj.gcd(g)==s**0
    print('Prime',p,'nine rows, resultant degrees 4965 and 5096, monic gcd degree 1116, three exceptional checks passed.')

if __name__=='__main__':
    for prime in (1000003,998244353):
        verify(prime)
