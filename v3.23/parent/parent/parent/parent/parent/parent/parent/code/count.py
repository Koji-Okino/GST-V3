"""Build or check the single-record counts."""
from base import *
from low import solve
from fractions import Fraction
def main():
    rs=raw_counts(sys.argv[1],ids+list(range(1000,1027)))
    assert all(len(t)==12 and t[1]>0 for t in rs)
    w={i:a for i,a,*_ in rs if i<1000}
    a={patterns[i-1000]:n for i,n,*_ in rs if i>=1000}
    positive=a[0,0,0]
    z={}
    for k in reversed(patterns):
        z[k]=a[k]-sum(v for h,v in z.items() if all(i==0 or i==j for i,j in zip(k,h)))
        assert z[k]>=0
    assert sum(z.values())==positive
    U=17694*6
    mat=[[790,2756,588],[894,5898,2055],[0,3142,1571]]
    histogram=Counter()
    best=E['best_new_records']
    cube={frozenset([6,18,19,41,62,67,*p]) for p in product(*pairs)}
    assert {V[i] for i in best}==cube and len(best)==8
    for (i,j,k),n in z.items():
        assert n*U==positive*mat[i][j]*[1,4,1][k]
        histogram[2**((i,j,k).count(0))]+=n
    m=sum(w[j] for j in best)
    assert Fraction(m,positive)==Fraction(11,271779840)
    coeff=sorted([p,t,n] for (p,t),n in solve(20).items())
    assert [(p,t) for p,t,n in coeff]==[(r,0) for r in range(1,7)]
    emit('data/counts.json',dict(ordinary=w,exception=coeff,
       repair_total=positive,repair_best=m,repair_choices=dict(histogram),
       repair_matrix=mat,repair_table=[[list(k),a[k],z[k]] for k in patterns],
       split_statistics=[[t[0],t[2:]] for t in rs]))
    print('Ordinary',len(w),'distinct counts',len(set(w.values())))
    print('Exception',coeff)
    print('Repairs',positive,'minimum additions',m,'multiplicities',dict(histogram))
if __name__=='__main__':main()
