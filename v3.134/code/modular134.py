"""Supplementary check of the two minors in two finite characteristics.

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
    nums.append(sum(u[i]*(v[i-2]*l[i-1]-l[i-2]*v[i-1]) for i in range(3)))
    den = (*den, (t-1)*(w-1)*m*m)
    polynomials = []
    for X,Y,bound in zip(nums,den,[8,8,8,10],strict=True):
        poly=quotient(X,coefficient_list(Y,0)[0])
        assert poly.degrees()[-1] == bound
        polynomials.append(coefficient_list(poly,bound))
    return polynomials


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
    return current[(1<<len(cols))-1]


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
    polys = rows_at_prime(p)
    t,w = polys[0][0].context().gens()
    flip = lambda Y: Y.compose(w,t)
    assert [[flip(x) for x in row[::-1]] for row in polys] == [
        polys[i] for i in (1,0,2,3)]
    d0=t*w
    q,n = d0-2,d0**2-3*d0+1
    base=w**2*(t-1)**4*(w-1)**6*(d0-1)**2*q*n**12
    parts=[]
    for counts,den in [((3,3,3,1),base),((4,4,3,0),base*w**2*(t-1)*(w-1)**2*q)]:
        N=sum(counts)+1
        rows=[([0*t]*i+row+[0*t]*(N-i-len(row)))[1:]
            for cnt,row in zip(counts,polys) for i in range(cnt)]
        det=minor(rows,list(range(N-1)))
        numeric=nmod_mat([[int(v(3,7)) for v in row] for row in rows],p)
        assert int(det(3,7))==int(numeric.det())
        parts.append(quotient(det,den))
    X,Y=parts
    A,C=[symmetric(quotient(z-flip(z),t-w)) for z in (X,Y)]
    B=symmetric(X+flip(X))
    assert [v.degrees() for v in (A,B,C)]==[(53,87),(54,87),(53,87)]
    s,d=A.context().gens()
    U=A.resultant(B,'s')
    V=A.resultant(C,'s')
    D4=d**5-9*d**4+18*d**3+42*d**2-162*d+106
    div=d**14*(d-1)**512*(d-2)**112*(d*d-3*d+1)**263*(d-4)**2*(d-3)*(d*d-d+1)**2*D4
    assert U.degrees()==(0,7418) and V.degrees()==(0,7397)
    assert U.gcd(V)==quotient(div,d-4)
    assert U.gcd(quotient(V,div))==d**0
    print('Prime',p,'two minors, symmetry and 1175-degree monic gcd confirmed.',flush=True)


if __name__=='__main__':
    for p in (1000003,998244353):
        verify(p)
