"""Extra weighted order certificates at the origin and infinity.

Coordinates at the origin have x=u, w=v-s*u with s=0,1,-1.
Every other chart uses the unmodified pair of local coordinates.
"""
import limit
from flint import fmpz_poly
from endpoint137 import tests,t,r,z,v,X,Y
from corners140 import prepare,CASES,INF,lower
from weighted141 import label,ORDERS,samples,normalize,specialize,denominator

# Each row lists a,b,s and then (weight A, weight B, order m, layers h).
EXTRA=[
 (0,0,0,[(1,2,66,10)]),
 (0,0,-1,[(1,2,67,10)]),
 (0,0,1,[(4,7,343,17),(10,13,759,47)]),
 (INF,INF,0,[(2,5,124,32),(1,4,65,22),(1,5,66,26)]),
 (1,INF,0,[(4,3,198,27),(3,4,190,32)]),
 (-1,INF,0,[(4,1,69,14),(1,3,56,16)]),
 (0,INF,0,[(1,8,13,42)]),
]


def previous(a,b,s):
    known=[(1,1,CASES[a,b][3])]
    if s==1 or (a,b)!=(0,0):
        known.extend(item[:3] for item in ORDERS[a,b])
    return known


def main():
    polys=list(tests())
    T=fmpz_poly([0,1])
    count=0
    print('a b s A B m h curves q d r')
    for a,b,s,more in EXTRA:
        known=previous(a,b,s)
        data=[(name,f.compose(t,r,z,v+s*z,X,Y)) for name,f in polys] if s else polys
        rows,ordinary=prepare(data,a,b)
        for A,B,m,h in more:
            l=samples(known,A,B,m)
            assert l>0
            layers,q=normalize(rows,ordinary,A,B,h)
            values=set()
            for c in range(3,3+l):
                d=denominator(a,b,T**A,c*T**B+s*T**A)
                cert=lower(specialize(layers,c,h))
                assert q+cert-d-99*A*(a is INF)-97*B*(b is INF)>=m,(a,b,s,A,B,c,q,d,cert)
                values.add((d,cert))
            assert len(values)==1
            d,cert=values.pop()
            print(label(a),label(b),s,A,B,m,h,l,q,d,cert,flush=True)
            known.append((A,B,m))
            count+=l
    print('Additional weighted curves:',count)


if __name__=='__main__':
    main()
