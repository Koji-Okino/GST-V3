"""Real restrictions on the 546 undecided projections of v3.146."""
import limit
from collections import Counter, defaultdict
from itertools import permutations, product
from math import prod
from flint import fmpz_mpoly_ctx
from alternate146 import check, packets, relation, survivors, profiles


def determinant():
    R = fmpz_mpoly_ctx.get(('c','d','t'))
    c,d,t = R.gens()
    P, Q = t, (t-c)*(t-d)
    D = (d-c)*(d-1)
    A, B = -t*t+(2-c-d)*t+c*d, D*t-2*d*(t-c)*(t-1)
    assert (Q-A).subs({'t':0}) == 0 and (Q-A).subs({'t':1}) == 0
    assert (B-D*P).compose(c,d,c) == 0 and (B+D*P).compose(c,d,d) == 0
    def coeff(f,i):
        return R.from_dict({(u,v,0):k for (u,v,w),k in f.to_dict().items() if w==i})
    def rows(F,G,H):
        # Four pseudo-division steps give [t^2]H to the fourth times the remainder.
        top = coeff(H,2)
        def reduce(g):
            for j in (5,4,3,2):
                g=top*g-coeff(g,j)*t**(j-2)*H
            assert g.degrees()[2] <= 1
            return coeff(g,0),coeff(g,1)
        return list(zip(*(reduce(x) for x in (F,t*F,-G,-t*G)),strict=True))
    M = rows(D**2*P**2,B**2,A) + rows(Q**2,A**2,B)
    det = 0
    for p in permutations(range(4)):
        inv=sum(x>y for j,x in enumerate(p) for y in p[j+1:])
        det+=(-1)**inv*prod(M[i][j] for i,j in enumerate(p))
    H = d**2*c**2+d*(d*d-4*d+1)*c+(d*d-d+1)**2
    resultant=A.resultant(B,'t')
    assert det==1024*c**4*d**8*(c-d)**2*(d-1)**4*resultant*H
    print("Reflection determinant, resultant and quadratic discriminant verified.")
    assert H.discriminant('c') == -3*d**2*(d*d-1)**2
    assert H.subs({'d':-1})==(c-3)**2 and resultant(3,-1,0)==0


def diagonal(c,m,h,p):
    if len(c)!=1 or len(m)!=7 or sum(m.values())!=10:
        return True
    assert {q for q,r in m.items() if r==2}=={(0,1,1),(1,0,1),(1,1,0)}
    assert {q for q,r in m.items() if r==1}=={(1,0,0),(0,1,0),(0,0,1),(1,1,1)}
    return any(m[q]==2 and all(v%2==0 for v in h[q].values())
               and all(r.count(x)%2==0 for x in r) for q,r in zip(m,p,strict=True))


def main():
    determinant()
    cases=defaultdict(set)
    accepted=defaultdict(set)
    trials=Counter()
    for w,c,m,h in survivors():
        opts = [packets(m[q], h[q].get(0,0), h[q].get(1,0)) for q in m]
        for p in product(*opts):
            rows = tuple(sorted(q+(v,) for q,r in zip(m,p,strict=True) for v in r))
            if sum(r[3]!=1 for r in rows)>4:
                continue
            s=check(rows,h)
            if s not in ('free','linear'):
                continue
            cases[w,c].add(s)
            if not diagonal(c,m,h,p):
                trials[len(c),'diagonal']+=1
                continue
            if w=='220000222222011' and c in ((2,4),(3,4)):
                assert s=='linear'
                K=relation(rows)[1]
                assert all(x==-K[3] for x in K[:3])
                fixed={(1,0,r) for r in (-1,1)}|{(0,1,r) for r in (-1,1)}
                assert m==dict.fromkeys(fixed|{(1,1,1)},1)|{(1,0,0):2,(0,1,0):2}
                for q in fixed:
                    assert h[q]=={(1+q[2])//2:2}
                assert h[1,0,0]==h[0,1,0]=={0:2,1:2} and h[1,1,1]=={1:1}
                trials[len(c),'reflection']+=1
                continue
            accepted[w,c].add(s)
            trials[len(c),'keep']+=1
    tag=lambda s:'A' if 'free' in s else 'B'
    assert Counter((len(c),tag(s)) for (w,c),s in cases.items())=={(1,"A"):479,(2,"A"):60,(2,"B"):7}
    assert Counter((len(c),tag(s)) for (w,c),s in accepted.items())=={(1,"A"):369,(2,"A"):60,(2,"B"):5}
    assert trials=={(1,"keep"):1021,(1,"diagonal"):529,(2,"keep"):70,(2,"reflection"):2}
    print('Old', Counter((len(c),tag(s)) for (w,c),s in cases.items()))
    print('New', Counter((len(c),tag(s)) for (w,c),s in accepted.items()))
    print('Packets',trials)
    print('Remaining B centers',sorted((w,tuple(i+1 for i in c)) for (w,c),v in accepted.items() if tag(v)=='B'))
    count=Counter(w for (w,c) in accepted)
    assert Counter(count[w] for w in profiles)=={0:653,1:213,2:74,3:23,4:1}
    assert len(accepted)==434 and 10940-len(accepted)==10506
    print('Profiles by open centers',sorted(Counter(count[w] for w in profiles).items()))
    print('Open',len(accepted),'birational',10940-len(accepted))

if __name__=='__main__':
    main()
