"""Nine reducible members over K and their transverse intersections.

A mask records the four prescribed points of one (1,1) graph. The last
factor absorbs exactly the multiplicities still needed at the nine points.
All kernels and products are formed over K before reduction at 10009.
"""
from net import (p, T, marks, kernel, product, bar, univar, coeff, coordinates,
                 ordinary, net, equations, dot, elt)

# Mixed coordinates (u,v,1) after reduction, followed by graph masks.
CASES = [
    (9789, 9257, '000101101'),
    (5585, 5057, '000110110'),
    (1980, 4532, '000011011'),
    (4662, 9438, '101000101', '010101010'),
    (6507, 8108, '101101000', '010010101'),
    (151, 6281, '001110001', '110000110'),
    (2716, 4080, '100011100', '011000011'),
    (7413, 2051, '100100011', '011011000'),
    (8538, 893, '110110000', '001001110'),
]
CENTERS = [(u,v) for u,v,*masks in CASES]


def restrict(graph, other, degree):
    """Restrict a form of s-degree 'degree' to [s:1]=[-B(t):A(t)]."""
    A,B = coeff(graph,1),coeff(graph,0)
    assert A[0]*B[1] != A[1]*B[0]
    return sum(coeff(other,i)*(-B)**i*A**(degree-i) for i in range(degree+1))


def residual_check(f,m,n,orders):
    # An additional singularity forces another double zero of this discriminant.
    assert f.degrees() == (m,n)
    common = coeff(f,0)
    for i in range(1,m+1):
        common = common.gcd(coeff(f,i))
    assert common.degree()==0  # No entire finite t-fiber.
    D = univar(f.discriminant('s'))
    assert D.degree() == (2*m-2)*n
    for (x,y),order in zip(marks,orders,strict=True):
        if order == 2:
            D,r = divmod(D,(T-y)**2)
            assert not r
    assert D.degree() == {3:6,2:4}[m]
    assert D.gcd(D.derivative()).degree() == 0 and all(D(y) for x,y in marks)


def check(u,v,masks,W,line):
    r = len(masks)
    assert r in (1,2)
    orders = [list(map(int,mask)) for mask in masks]
    assert all(len(m)==9 and set(m)=={0,1} and sum(m)==4 for m in orders)
    left = [2-sum(column) for column in zip(*orders,strict=True)]
    assert min(left)==1 and left.count(2)==9-4*r
    m,n = 4-r,5-r
    factors = [kernel(1,1,h) for h in orders] + [kernel(m,n,left)]
    whole = product(*factors)
    vector = [whole[i,j] for i in range(5) for j in range(6)]
    assert all(dot(row,vector)==elt(0) for row in equations(4,5,[2]*9))

    f = bar(whole)
    a,b,c = coordinates(f)
    assert c and (a-c*u)%p == (b-c*v)%p == 0
    assert f == c*(u*W[0]+v*W[1]+W[2])
    assert (line[0]*u+line[1]*v+line[2])%p
    ordinary(f)
    reduced = [bar(h) for h in factors]
    residual_check(reduced[-1],m,n,left)

    # Each graph meets the whole complementary (3,4) divisor in seven
    # distinct points. A multiple root would include any triple intersection.
    extra = 0
    for j,mask in enumerate(orders):
        g = reduced[j]
        assert g.degrees() == (1,1)
        assert [int(not g(x,y)) for x,y in marks] == mask
        h = bar(product(*(factors[:j]+factors[j+1:])))
        H = restrict(g,h,3)
        assert H.degree() == 7 and H.gcd(H.derivative()).degree() == 0
        assert all(H(y)==0 for (x,y),flag in zip(marks,mask,strict=True) if flag)
        extra += H.degree()-sum(mask)
    if r==2:
        # The two graph intersections are off the marks and were counted twice.
        C = restrict(reduced[0],reduced[1],1)
        assert C.degree()==2 and C.gcd(C.derivative()).degree()==0
        extra -= C.degree()
    assert extra == 2+r
    return extra


def main():
    W,G,line = net()
    assert len(set(CENTERS))==len(CASES)==9
    print('u v extra nodes and graph masks')
    for u,v,*masks in CASES:
        print(u,v,check(u,v,masks,W,line),*masks)
    print('Nine exact products off the pencil, nine ordinary marks each.')
    print('All 15 degree-seven restrictions are squarefree.')


if __name__=='__main__':
    main()
