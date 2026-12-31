"""Integer certificates for strict inequalities between split heights.
C must contain all joint rays (with their 41 contact coordinates).
A certificate (S,p,q,b,mark,delta) proves q*h(S) < p*T. Here T sums the nine split heights.
delta encodes multiples of differences of contacts at two marks.
"""
from core import key
certificates = [
    ('A',1,3,1,'GA',''),
    ('F',3,11,3,'GA','-2*KGF 4*KGI 1*KGL 8*KGN 2*KGO 4*KGW 4*KGV'),
    ('H',26,75,2,'GA','23*MGB 23*MGF -30*MGH 23*MGI 32*KGJ 7*MGJ 40*KGN 56*KGO 7*MGO 36*KGS'),
    ('I',7,27,8,'GA','24*KGA 24*KGB 14*MGB 28*KGF -17*KGI 19*MGJ 24*KGO 27*MGO -14*MGQ 7*MKP 8*KGV 15*MGV'),
    ('N',7,27,3,'GA','4*KGA 15*KGB 8*MGB 12*KGF 8*MGF -4*KGN -8*MGN 16*MGQ 8*KGS 16*KGV'),
    ('ABF',1,2,1,'GH','-1*KGB 1*KGH 1*KGI'),
    ('ABFNO',2,3,2,'GA','-2*MGB 2*MGH 1*MGI 2*MGL -2*MGO 1*MGW'),
    ('NO',2,5,2,'GA','2*KGH 5*KGJ 1*MGJ 1*MGL -2*KGO -1*MGO 4*MGQ 3*MKP 1*KGS 1*KGV'),
    ('IL',21,47,15,'GA','10*KGA 58*KGB 228*MGB 130*KGF -23*MGI 252*MGJ -9*MGL 59*KGO 58*MGO -95*MGQ 33*MKP 31*KGV 136*MGV'),
    ('HJ',8,13,1,'GH','2*MGB 2*MGF -2*MGH 2*MGI 2*KGJ 8*MGL 7*KGO 1*KGS 2*KGW'),
    ('FHIJL',44,47,1,'GA','21*KGA 7*MGB 3*KGF -6*MGH 4*MGI 5*MGL 7*MGN 30*KGO 18*MGO 6*MKP 12*KGW'),
    ('QZPSWV',9,5,1,'GA','1*KGI 4*MGI 4*KGJ 4*MGL 3*KGS'),
]
idx={p[0]+y:i for i,(p,y) in enumerate(key)}
def check(kept):
    rays=set(v for f,tr,C in kept for v in C)
    for S,p,q,b,mark,delta in certificates:
        coeff=[0]*len(key)
        for y in 'ABFHIJLNO':
            coeff[idx['G'+y]]=b*(p-q*int(y in S))
        if S=='QZPSWV':
            for y in S:
                coeff[idx['KP' if y=='P' else 'G'+y]]-=b*q
        for term in delta.split():
            a,tag=term.split('*')
            i,j,y=tag
            coeff[idx[i+y]]+=int(a)
            coeff[idx[j+y]]-=int(a)
        val={v:sum(x*z for x,z in zip(v,coeff)) for v in rays}
        assert min(val.values())>=0
        equality={v for f,tr,C in kept if all(not val[u] for u in C) for v in C}
        assert all(not v[idx[mark]] for v in equality)
        print(S,p,q,b,mark,sum(t==0 for t in val.values()),len(equality))
