"""Alternative packet and label enumeration, symbolic row checks and rank controls."""
import limit
from collections import Counter
from functools import lru_cache
from itertools import product
from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly
from packets147 import (projection_trials,matchings,trace_status,conic_obstruction,
                        reflection_obstruction,profiles)
import projection148 as main_check


def conic_and_rows():
    R=fmpz_mpoly_ctx.get(('k','S','T'))
    k,S,T=R.gens()
    one=R.constant(1)
    zero=R.constant(0)
    u=2*k*(1+k**2)*(T**2-S**2)
    v=2*(1-k**4)*S*T
    w=2*k*(1-k**2)*(T**2+S**2)
    assert (1-k**2)**2*u**2+4*k**2*v**2==(1+k**2)**2*w**2
    # Recover the original conic point from the three pair products.
    a=(u*w+u*v,v*w+u*v,v*w+u*w)
    assert [a[0]+a[1]-a[2],a[1]+a[2]-a[0],a[2]+a[0]-a[1]]==[2*u*v,2*v*w,2*u*w]
    nodes=[(one,one),(-one,one),(zero,one),(one,zero),
           (k,one),(-k,one),(one,k),(-one,k),(S,one)]
    marks=['011','011','101','101','111','010','100','001','110']
    tested=0
    for j,((U,V),q) in enumerate(zip(nodes,marks,strict=True)):
        # S in the last evaluation represents a square root of -1.
        def evaluate(F):
            return F.compose(k,U,V)%(S**2+1)
        z=a[q.index('1')]
        point=tuple(evaluate(F) for F in a)
        assert evaluate(z) and point==tuple(int(h)*evaluate(z) for h in q)
        def columns(F):
            # Return coefficients over Z[k], keeping both parts at +/-i.
            result=[fmpz_poly([]),fmpz_poly([])]
            for (e,b,c),value in evaluate(F).terms():
                assert b in (0,1) and not c
                result[b]+=fmpz_poly([0]*e+[value])
            return result[:2 if j==8 else 1]
        def basis(n):
            return [S**i*T**(n-i) for i in range(n+1)]
        M,T5,L=basis(9),basis(5),basis(1)
        for label in ('','0','1','00','01','11'):
            expected=[]
            if label:
                h=int(label[0])
                norm=M+[-h*z*x for x in T5]+[h*h*z*z*x for x in L]
                forms=[norm]
                if len(label)==2:
                    trace=[zero]*10+T5+[-sum(map(int,label))*z*x for x in L]
                    forms.append(trace)
                    if label[0]==label[1]:
                        # Use the full derivative and add h*z' times the trace row.
                        chart='S' if V==one else 'T'
                        forms.append([r.derivative(chart)+h*z.derivative(chart)*t
                                      for r,t in zip(norm,trace,strict=True)])
                for row in forms:
                    expected.extend(list(r) for r in zip(*map(columns,row),strict=True))
            assert main_check.constraints(j if j!=8 else -1,label)==expected
            tested+=1
    print('Conic, marks and all',tested,'place/label row systems verified symbolically.')


def controls():
    k=main_check.k
    O,I=0*k,0*k+1
    # A polynomial obstruction, a unit gcd and a deficient matrix with a column swap.
    A=[[I,k,O],[O,I,I],[O,O,k-2],[O,O,(k-2)*(k+1)]]
    assert main_check.minors(A)==(k-2,None)
    A[-1][-1]=k-3
    assert main_check.minors(A)==(I,None)
    B=[[I,k,k],[O,O,I],[I,k,k+1]]
    g,v=main_check.minors(B)
    assert g is None and v in ([-k,I,O],[k,-I,O])
    # Test the actual projected gradient matrix on two explicit decics.
    x=fmpz_poly([0,1])
    for D,expected in (((x**4-1)**2*(x**2-4),11),(x**10-1,12)):
        G=main_check.gradient([I*c for c in D.coeffs()])
        assert fmpz_mat([[int(c[0]) for c in r] for r in G]).rank()==expected
        g,_=main_check.minors(G)
        assert (g is None)==(expected==11)
        U,V=fmpz_poly([1,1,0,0,2,-1]),fmpz_poly([1,-2,4,-1,0,0])
        actual=fmpz_poly([sum(int(c[0])*r for c,r in zip(row,
                          [U[j] for j in range(6)]+[V[j] for j in range(6)],strict=True)) for row in G])
        assert actual==U*D.derivative()+V*(10*D-x*D.derivative())
    print('Three minor controls and two gradient controls passed.')


@lru_cache(None)
def fill(n,z,o,p):
    # Try all strings at all positions, without first allocating pairs.
    possible=[]
    for words in product(('', '0','1','00','01','11'), repeat=n):
        letters=''.join(words)
        if letters.count('0')!=z or letters.count('1')!=o:
            continue
        if tuple(sorted(sum(map(int,t)) for t in words if len(t)==2))==p:
            possible.append(words)
    assert possible
    return possible


def enumerate_labels(m,height,packet):
    for start in product(*(fill(m[q],height[q].get(0,0),height[q].get(1,0),packet[q]) for q in m)):
        words=dict(zip(m,start,strict=True))
        for i in range(3):
            j,l=[r for r in range(3) if r!=i]
            lookup={ (q[j],q[l],q[i]):w for q,w in words.items() }
            first,second=lookup[1,1,0]
            if first!=second:
                continue
            result=lookup[0,1,1]+lookup[1,0,1]+(first,)
            for q in ((1,1,1),(0,1,0),(1,0,0),(0,0,1)):
                result+=lookup[q]
            yield result


def recount():
    old=Counter()
    new={}
    flags=Counter()
    all_labels=Counter()
    for word,c,m,h in projection_trials():
        options=[matchings(m[q],h[q].get(0,0),h[q].get(1,0)) for q in m]
        for packet in product(*options):
            data=dict(zip(m,packet,strict=True))
            rows=tuple(sorted(q+(s,) for q in m for s in data[q]))
            if sum(s!=1 for *_,s in rows)>4:
                continue
            state,kernel=trace_status(rows,h)
            if not state or conic_obstruction(len(c),m,h,data) or reflection_obstruction(m,h,kernel):
                continue
            old[word,c]+=1
            flags[len(c),sum(m.values())]+=1
            if len(c)==1 and sum(m.values())==10:
                assert len(m)==7
                reconstructed=Counter(enumerate_labels(m,h,data))
                assert reconstructed==Counter(main_check.assignments(m,h,data))
                all_labels.update(reconstructed)
            else:
                new[word,c]=min(state,new.get((word,c),state))
    assert len(old)==434 and sum(old.values())==1091
    assert flags=={(1,10):730,(1,9):291,(2,9):1,(2,10):69}
    assert sum(flags.values())-flags[1,10]==361
    assert len(new)==249 and Counter(len(c) for w,c in new)=={1:184,2:65}
    assert len(all_labels)==2477 and sum(all_labels.values())==2915
    assert sum(len(l)==9 for l in all_labels)==2477
    centers=Counter(w for w,c in new)
    assert Counter(centers[w] for w in profiles)=={0:768,1:157,2:26,3:12,4:1}
    B={key for key in new if new[key]=='B'}
    assert B=={('111101221221111',(1,2)),('111101221221111',(3,4)),
               ('111110122111221',(1,3)),('210001122232101',(4,5)),('210001221222111',(3,4))}
    print('Choice counts by center size and total multiplicity:',sorted(flags.items()))
    print('730 excluded choices and 361 retained. Open centers 434 to 249.')
    print('Direct label placements:',sum(all_labels.values()),'distinct',len(all_labels))
    print('Remaining reflection centers:',sorted(B))


if __name__=='__main__':
    conic_and_rows()
    controls()
    recount()
