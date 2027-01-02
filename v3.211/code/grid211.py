"""Exact ranks of the original coefficient rows, over the rationals.

No affine interpolation, determinant certificates or row-reduction rules
for the layers enter this calculation. All ranks use integer matrices.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import factorial, gcd, prod
from flint import fmpz_mat


def parts(h, w):
    """Exponent vectors of weight exactly w in parts 2 through h."""
    if h == 2:
        if w % 2 == 0:
            yield (w//2,)
        return
    for x in range(w//h + 1):
        for rest in parts(h-1, w-h*x):
            yield rest + (x,)


def rank(rows):
    return fmpz_mat(rows).rank() if rows else 0


def exchange_check(H, M, k, P, S, S_rank):
    """Check a basis of the full kernel in (43), with the row scales of (41)."""
    assert k == 2*M+3
    T, b = M+2, M//2+1
    # high was collected in order of length, then weight and then parts().
    labels = sorted(((m,w) for w in range(T+1) for m in P[w]),
                    key=lambda pair: sum(pair[0]))
    pos = {m:i for i,(m,w) in enumerate(labels)}
    assert len(S) == len(pos) == len(labels)

    def scale(w):
        return H**(w//2) * factorial(w//2)

    # Unscaled relation vectors are multiplied by diag(scale(k)/scale(k-w)).
    # This removes the row scales of (41) up to one common integer.
    diag = []
    for m,w in labels:
        q,r = divmod(scale(k),scale(k-w))
        assert r == 0
        diag.append(q)
    euler = []
    exchange = [0]*len(labels)
    for a,(m,w) in enumerate(labels):
        if w <= T-H+1:
            v = [0]*len(labels)
            l = k-w
            v[a] = H*l
            for h in range(2,H+1):
                z = H*l-(H+M)*h
                if z:
                    target = list(m)
                    target[h-2] += 1
                    v[pos[tuple(target)]] = z
            assert all(sum(labels[i][0]) < b for i,c in enumerate(v) if c)
            euler.append(v)
        if w in (M+1,M+2):
            # scale(T) times the coefficient of [m] in R.
            l = sum(m)
            z = prod(M-H*j for j in range(l))
            q,r = divmod(factorial(b),prod(factorial(j) for j in m))
            assert r == 0
            exchange[a] = (1 if w == T else -1) * z * H**(b-l) * q
    lead = {m:exchange[i] for i,(m,w) in enumerate(labels) if sum(m)==b}
    z = prod(M-H*j for j in range(b))
    expected = {(b,)+(0,)*(H-2): (-z if M%2 else z)}
    if M%2:
        expected[(b-1,1)+(0,)*(H-3)] = b*z
    assert z and lead == expected
    relations = euler+[exchange]
    A = fmpz_mat([[x*d for x,d in zip(row,diag)] for row in relations])
    assert (A*fmpz_mat(S)).is_zero()
    assert A.rank() == len(relations) == len(S)-S_rank
    return len(S), len(S[0]), len(euler), 1, sum(bool(x) for x in exchange)


def grid(H, M, k, ps):
    assert H >= 5 and gcd(M,H) == 1 and ps
    below = M < 2*ps[0]
    assert all(p >= 2 and (M < 2*p if below else M > 2*p) and (M-p-1)*H-2*M > max(M,H)
               for p in ps)
    T = k-M-1
    layer_max = max(0, T//2)
    last = max(max(ps), layer_max-1)
    P = [list(parts(H,w)) for w in range(k+1)]
    columns = {d:i for i,d in enumerate(P[k])}
    dim = len(columns)

    # Coefficient in g_w at d times H^L L!, L=floor(w/2).
    # Multiplying each row by its own nonzero scalar preserves all ranks.
    f = [factorial(j) for j in range(k//2+1)]
    falling = [1]
    for j in range(k//2):
        falling.append(falling[-1]*(M-H*j))
    coeff = []
    for w, group in enumerate(P):
        L = w//2
        coeff.append([(d, falling[sum(d)] * H**(L-sum(d)) *
                       (f[L]//prod(f[x] for x in d))) for d in group])

    rows = [[] for _ in range(last+1)]
    high = [[] for _ in range(layer_max+1)]
    for w, group in enumerate(P):
        for m in group:
            s = sum(m)
            if s > last and w > T:
                continue
            r = [0]*dim
            for d, a in coeff[k-w]:
                r[columns[tuple(x+y for x,y in zip(m,d))]] = a
            if s <= last:
                rows[s].append(r)
            if w <= T:
                high[s].append(r)

    # Independent length counts from a bivariate product, as well as
    # the complete intersection count from the univariate numerator.
    lengths = [[0]*(k+1) for _ in range(k//2+1)]
    lengths[0][0] = 1
    for h in range(2,H+1):
        for s in range(1,k//2+1):
            for w in range(h,k+1):
                lengths[s][w] += lengths[s-1][w-h]

    def count(s, bound):
        return sum(lengths[s][:bound+1]) if s >= 0 and bound >= 0 else 0

    A = [sum(t) for t in zip(*lengths)]
    assert A[k] == dim
    for i in range(M+1,M+H):
        for w in range(k,i-1,-1):
            A[w] -= A[w-i]
    S = sum(high, [])
    S_rank = rank(S)
    assert S_rank == dim-A[k]
    Y, Y_rank = [], 0
    cutoff = 0
    checks = []
    layers = []
    special = (H,M,k) == (7,10,25)
    for s in range(max(last,layer_max)+1):
        N = count(s,T)
        E = count(s-1,T-H+1)
        cutoff += N-E
        if N:
            assert N == len(high[s])
            if 2*s < M or special or below:
                gain = rank(Y+high[s])-Y_rank
                layers.append((s,N,E,N-E,gain))
                if 2*s < M:
                    assert gain == N-E, (H,M,k,layers[-1])
        if s <= last:
            Y.extend(rows[s])
            Y_rank = rank(Y)
            assert Y_rank == sum(d[1]//2+sum(d[2:]) <= s for d in columns)
        if s in ps:
            Z = rank(sum(high[:s+1], []))
            U = rank(Y+S)
            intersection = Y_rank+S_rank-U
            if below:
                assert k==2*M+3 and Z==intersection==S_rank==cutoff-1
                assert all(g==r-int(j==layer_max) for j,_,_,r,g in layers)
                assert layers[-1][3:] == (1+M%2,M%2)
                print(s,H,M,k,layer_max,cutoff,S_rank,*layers[-1][3:])
                continue
            assert Z == cutoff, (H,M,k,s,Z,cutoff)
            if k <= 2*M+4+M%2:
                assert intersection == cutoff
            checks.append((s,Y_rank,Z,U,intersection,cutoff))
    if special:
        print('Case p H M k P S',4,H,M,k,dim,S_rank)
        print('s N_s E_s N_s-E_s layer_rank')
        for row in layers:
            print(*row)
        print('p Y_p z_p Y_p+S i_p cutoff')
        for row in checks:
            print(*row)
        y4, z4, u4, i4, b4 = next(r[1:] for r in checks if r[0]==4)
        local = sum(g for s,n,e,b,g in layers if s>4)
        assert (dim,S_rank,y4,z4,u4,i4,b4)==(127,81,108,68,121,68,68)
        assert layers[-3:] == [(5,12,1,11,11),(6,4,0,4,1),(7,1,0,1,0)]
        assert u4-y4 == local+1 == S_rank-b4
        # Quotient by Y_4 and only the previously adjoined high layers.
        joint = sum(rows[:5], [])
        previous = y4
        print('s cumulative_rank gain_over_previous')
        for s in (5,6,7):
            joint.extend(high[s])
            new = rank(joint)
            print(s,new,new-previous)
            previous = new
        assert previous == u4
        print('Above p=4: layer_sum joint_gain gain_minus_sum S_minus_cutoff',
              local,u4-y4,u4-y4-local,S_rank-b4)
    if below:
        return exchange_check(H, M, k, P, S, S_rank)
    return (len(checks),sum(2*s<M for s,n,e,b,g in layers),
            sum(i==b for p,y,z,u,i,b in checks),dim)


if __name__ == '__main__':
    print('H M k p_count nonempty_layers_2s<M intersections_equal_cutoff columns')
    totals = [0]*4
    triples = grids = beyond = 0
    for H,M in ((5,8),(5,11),(5,13),(5,16),(6,7),(6,11),(7,6),
                (7,8),(7,9),(7,10),(7,11),(8,7),(9,7),(9,8),(10,7)):
        ps = [p for p in range(2,(M+1)//2) if (M-p-1)*H-2*M>max(M,H)]
        triples += len(ps)
        weights = [M, M+5, 2*M+2, 2*M+3, 2*M+4, 2*M+5, 2*M+6]
        if (H,M) in ((5,8),(6,7),(7,6)):
            weights.append(3*M+6)
        for k in weights:
            grids += 1
            if k > 2*M+4:
                beyond += len(ps)
            result = grid(H,M,k,ps)
            print(H,M,k,*result)
            totals = [a+b for a,b in zip(totals,result)]
    print('Totals',*totals)
    print('Triples grids cases_beyond_2M+4',triples,grids,beyond)

    summary = [0]*5
    print("Below p H M k b cutoff S r_b rho_b")
    for p,H,M in [(4,15,7),(4,16,7),(5,10,9),(5,11,9),(6,9,11),(6,11,10),
                  (7,8,13),(8,9,14),(8,10,13)]:
        data = grid(H,M,2*M+3,[p])
        summary = [a+b for a,b in zip(summary,data)]
    print("Below totals: labels columns Euler exchange nonzero_exchange_terms")
    print(*summary)
