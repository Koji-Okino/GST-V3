"""Second exact check of the reciprocal charts. Python 3.10 or later.

Use independent projective lifts (1,i) for the order and sign calculation.
Determine the signs also by cyclic transport, retaining all multiplicities.
The proof identities use formal variables in dense rectangular matrices.
No coordinates of the test lifts enter those matrices.
"""
import limit
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path
import json
import sys

def sign(t):
    return (t > 0) - (t < 0)

def letter(t):
    return 1 if t.isupper() else -1

# Work with four free contrast entries. Encode each block sum directly.
def contrasts():
    for a,b,c,d in product(range(-2,3), repeat=4):
        f = -a-b-c-d
        v = (a,b,c,d,f)
        if abs(f)>2 or gcd(*v)!=1 or next(k for k in v if k)<0:
            continue
        values = (a,b,a+b,a+c,a+d,a+f,b+c,b+d,b+f,c+d,c+f,d+f)
        data = dict(zip("ABFGHIJKLMNO",values))
        deg = 9-sum((1 if k in 'ABGKM' else 2) for k in data if data[k]==0)
        yield v[:4],data,deg

def cyclic(w,double,values):
    """Compute forced gaps on the uncut word, before choosing any chart."""
    n = len(w)
    s = [letter(c)*sign(values[c.upper()]) for c in w]
    visible = [i for i in range(n) if s[i]]
    changed = set()
    for k,left in enumerate(visible):
        right = visible[(k+1)%len(visible)]
        between = [(left+t)%n for t in range(1,(right-left-1)%n+1)]
        parity = int(left>=right)+sum(w[i].upper()!=double for i in between)
        if s[left]*s[right]!=(-1)**parity:
            changed.add((left,right))
    return changed

def difference(x,y):
    return tuple(a-b for a,b in zip(x,y))

def scale(k,x):
    return tuple(k*a for a in x)

def outer(x,y):
    return tuple(a*b for a in x for b in y)

def unique(items):
    return list(dict.fromkeys(items))

class Axis:
    def __init__(self,w,double,num,den,rows):
        n = len(w)
        p = self.pole = den.index(0)
        c = w[p].upper()
        value = {i:Fraction(num[i],den[i]) for i in range(n) if i!=p}
        order = sorted(value,key=value.get)
        assert order == [(p+j)%n for j in range(1,n)]
        self.value = value
        hidden = [t for t in 'FHIJLNO' if t not in w.upper()]
        self.hidden = hidden
        last = len(order)+len(hidden)
        size = last+(1 if c==double else 4)
        self.units = [tuple(int(i==j) for j in range(size)) for i in range(size)]
        self.at = dict(zip(order+hidden,self.units))
        self.strict = [difference(self.at[b],self.at[a]) for a,b in zip(order,order[1:])]
        self.eq = []
        self.res = {}
        # For a degree-nine form the affine sign is scaled by den(i)^(-9).
        # The leading coefficient at the pole uses num(p)^(-9).
        leading = letter(w[p])*sign(num[p])
        for j,(v,labels,e,changes) in enumerate(rows):
            b = labels[c]
            visible = [i for i in order if labels[w[i].upper()]]
            invisible = [i for i in order if i not in visible]
            assert e<=9 and len(changes)<=e
            mult = {i:1+int(w[i].upper()==double) for i in invisible}
            degree = sum(mult.values())+2*sum(labels[t]==0 for t in hidden)
            assert degree==9-e-(0 if b else 1+int(c==double))
            signs = {}
            for i in visible:
                raw = letter(w[i])*sign(den[i])*sign(labels[w[i].upper()])
                divisor = prod(sign(value[i]-value[k])**mult[k] for k in invisible)
                signs[i] = raw*leading*divisor
            W = [0]*last+([b] if c==double else list(v))
            if b==0:
                count = sum(signs[a]!=signs[k] for a,k in zip(visible,visible[1:]))
                assert count==sum((a,k) in changes for a,k in zip(visible,visible[1:]))
                if c!=double and visible and count==e:
                    self.strict.append(scale(-signs[visible[-1]],W))
                continue
            # Use forced gaps from cyclic transport. Verify every one against
            # the signs obtained from the projective transformation above.
            ends = [p]+visible+[p]
            limits = [(-1)**e]+[signs[i]*sign(b) for i in visible]+[1]
            direct = {(ends[i],ends[i+1]) for i in range(len(ends)-1)
                      if limits[i]!=limits[i+1]}
            assert direct==changes
            m = abs(b)
            z = list(scale(sign(b),W))
            for k,i in enumerate(order):
                z[k] -= m*mult.get(i,0)
            for k,t in enumerate(hidden,last-len(hidden)):
                if labels[t]==0:
                    z[k] -= m
            self.res[j] = (tuple(z),m)
            if e==0:
                self.eq.append(tuple(z))
            elif len(changes)==e:
                for side in (0,1):
                    edge = [pair[side] for pair in changes]
                    if p not in edge:
                        test = z.copy()
                        for i in edge:
                            test[order.index(i)] -= m
                        self.strict.append(scale((-1)**side,test))
        self.strict = unique(self.strict)
        self.eq = unique(self.eq)

def matrices(w,double,p,q):
    n = len(w)
    rows = [(v,b,e,cyclic(w,double,b)) for v,b,e in contrasts()]
    assert len(rows)==165
    # X = sign(p-q)(i-q)/(p-i). Y = -1/X. Both maps preserve orientation.
    num = [sign(p-q)*(i-q) for i in range(n)]
    den = [p-i for i in range(n)]
    X = Axis(w,double,num,den,rows)
    Y = Axis(w,double,[-x for x in den],num,rows)
    assert X.value[q]==Y.value[p]==0
    common = [i for i in range(n) if i not in (p,q)]
    assert all(X.value[i]*Y.value[i]==-1 for i in common)
    C = min(common,key=lambda i:(i-p)%n)
    def diag(i):
        return outer(X.at[i],Y.at[i])
    one = scale(-1,diag(C))
    pos = [outer(a,b) for a in X.strict for b in Y.strict]
    eq = [outer(a,b) for a in X.eq+[X.at[q]] for b in Y.units]
    eq.extend(outer(a,b) for a in X.units for b in Y.eq+[Y.at[p]])
    eq.extend(difference(diag(i),diag(C)) for i in common)
    pos.append(one)
    weak = []
    for t in X.hidden:
        weak.append(scale(-1,diag(t)))
        pos.append(difference(diag(t),scale(-4,one)))
    for j,(_,_,e,changes) in enumerate(rows):
        if j not in X.res or j not in Y.res:
            continue
        sx,m = X.res[j]
        sy,k = Y.res[j]
        matrix = outer(sx,sy)
        if e==1:
            eq.append(difference(matrix,scale(-m*k,one)))
        if e==2 and len(changes)==2:
            # Endpoints are finite, or are the pole p at one end.
            # q is visible, so a forced gap cannot cross zero.
            signs = []
            for left,right in changes:
                if left==p:
                    signs.append(-1)
                elif right==p:
                    signs.append(1)
                else:
                    assert X.value[left]<X.value[right]
                    signs.append(sign(X.value[left]+X.value[right]))
                assert left==p or X.value[left]*signs[-1]>=0
                assert right==p or X.value[right]*signs[-1]>=0
            if prod(signs)<0:
                weak.append(matrix)
            else:
                pos.append(difference(scale(-4*m*k,one),matrix))
    # No cyclic change forces the sign at q to be positive.
    for j,(_,_,e,changes) in enumerate(rows):
        if e==2 and not changes and j in X.res and j in Y.res:
            weak.append(scale(-1,outer(X.res[j][0],Y.res[j][0])))
    return unique(pos),unique(eq),unique(weak)

def run(folder):
    records = json.loads((folder/'bilinear133.json').read_text('ascii'))
    allowed = {tuple(x) for x in json.loads((folder/'orders132.json').read_text('ascii'))}
    assert len(allowed)==73
    total = [0,0,0]
    for r,w,d,p,q,weights in records:
        allowed.remove((r,w,d))
        assert w.upper().count(d)==1 and d in 'FHIJLNO'
        assert type(p)==type(q)==int and 0<=p<len(w) and 0<=q<len(w) and p!=q
        pos,eq,weak = matrices(w,d,p,q)
        system = pos+eq+weak
        assert [i for i,k in weights]==sorted(set(i for i,k in weights))
        assert gcd(*(k for i,k in weights))==1
        combined = [0]*len(system[0])
        local = [0,0,0]
        for i,k in weights:
            assert type(i)==type(k)==int and 0<=i<len(system) and k!=0
            group = int(i>=len(pos))+int(i>=len(pos)+len(eq))
            assert group==1 or k>0
            local[group] += 1
            for j,t in enumerate(system[i]):
                combined[j] += k*t
        assert local[0]>0 and not any(combined)
        total = [a+b for a,b in zip(total,local)]
        print(w,p,q,'matrix entries',len(combined),'weights',*local)
    print('Two-chart second check',len(records),'strict, equality, weak',*total,
          'remaining',len(allowed))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'data')
