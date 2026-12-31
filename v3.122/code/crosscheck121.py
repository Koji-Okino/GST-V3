"""Supplementary exact reconstruction of Theorem 7, using only data/ and Python 3.10+.
Run python3 -B code/crosscheck121.py. No imports from the other verifiers."""
from collections import Counter
from itertools import product, permutations, combinations, pairwise
import json
from math import gcd
from pathlib import Path
import limit

if not __debug__: raise RuntimeError("Assertions required")
data=Path(__file__).resolve().parents[1]/'data'
def get(name):
    return json.loads((data/(name+'.json')).read_text())
base={int(i):word for i,_,word,*rest in
      (s.split() for s in (data/'orbits.tsv').read_text().splitlines()[1:])}
quadratic='FHIJLNO'
blocks=dict(zip("ABFGHIJKLMNO", "1 2 12 13 14 15 23 24 25 34 35 45".split()))
contrasts=[]
for v in product(range(-2,3),repeat=5):
    if sum(v)!=0 or gcd(*v)!=1 or v<tuple(-a for a in v):continue
    signs={}
    deg=9
    for c,b in blocks.items():
        a=sum(v[int(j)-1] for j in b)
        signs[c]=(a>0)-(a<0)
        signs[c.lower()]=-signs[c]
        if not a:deg-=1+(c in quadratic)
    contrasts.append((deg,signs))
assert len(contrasts)==165 and len(base)==14
by_degree=sorted(contrasts,key=lambda z:z[0])

def passes(w,d):
    # Direct sign walk starting at A. At the seam use residual degree for the sign.
    # Only the invisible simple roots change the running sign.
    for t,sig in by_degree:
        orient=1
        last=0
        count=0
        for c in w:
            z=orient*sig[c]
            if not z:
                if c not in d: orient=-orient
            else:
                if not last: first=z
                elif z!=last:
                    count+=1
                    if count>t:return False
                last=z
        assert last
        count+=last!=(-1)**t*first
        if count>t:return False
        assert (count-t)%2==0
    return True

def census():
    raw=0
    out=set()
    for row,seed in base.items():
        # Distinct slots for the three added letters in the *final* order.
        for a,b,c in combinations([q for q in quadratic if q not in seed.upper()],3):
            d=a+b+c
            for positions in permutations(range(1,len(seed)+3),3):
                for signs in product((a,a.lower()),(b,b.lower()),(c,c.lower())):
                    raw+=1
                    w=list(seed)
                    for j,char in sorted(zip(positions,signs)):w.insert(j,char)
                    if passes(w,d+d.lower()):out.add((row,''.join(w),d))
    assert (raw,len(out))==(1095600,1859)
    print('Unpruned signed insertions, survivors:', raw,len(out),flush=True)
    return out

def filtered():
    left=census()
    for name,count,want in [('cert',49,1368),('oneaxis',162,716),('three_linear',291,178)]:
        file=get(name)
        assert sum(map(len,file.values()))==count
        for i,recs in file.items():
            for w,d,q,coeff in recs:
                assert len(q)==1 and q in d and all(x in quadratic and w.upper().count(x)==1 for x in d)
                assert len(set(d))==len(d) and not set(d).intersection(base[int(i)].upper())
                assert ''.join(c for c in w if c.upper() not in d)==base[int(i)]
                check_linear(w,d,q,coeff)
        for i,w,d in list(left):
            projections={(''.join(c for c in w if c.upper() not in omit),
                          frozenset(d)-set(omit))
                         for j in range(3) for omit in combinations(d,j)}
            if any((z,frozenset(sub)) in projections for z,sub,*_ in file[str(i)]):
                left.remove((i,w,d))
        assert len(left)==want
        print(name,count,'certificates, leaving',len(left),flush=True)
    return left

def chart(w,d,q):
    """Chart at infinity q. Marks retain their original slot index, including repeats.
    The two endpoints are denoted by None. Each contrast yields its invisible
    contribution to the nine-root sum and a list of forced gap endpoints."""
    n=len(w)
    k=w.upper().index(q)
    mark=[(k+j)%n for j in range(1,n)]
    hidden=[c for c in quadratic if c not in w.upper()]
    for t,g in contrasts:
        if not g[q]:continue
        old=g[w[k]]
        endpoint=None
        gaps=[]
        invisible=Counter({c:1 for c in hidden if not g[c]})
        for i in mark+[k]:
            val=g[w[i]]*(1 if i>k else -1)
            if val==0:
                invisible[i]=2 if w[i].upper() in d else 1
                if invisible[i]==1:old=-old
                continue
            j=i if i!=k else None
            if val!=old:gaps.append((endpoint,j))
            endpoint=j
            old=val
        assert len(gaps)<=t and (t-len(gaps))%2==0
        yield t,mark,invisible,gaps

def check_linear(w,d,q,coeff):
    checks=[]
    equal=[]
    for rr,(t,mark,invis,gaps) in enumerate(chart(w,d,q)):
        if rr==0:checks=[{i:1,j:-1} for i,j in pairwise(mark)]
        if len(gaps)!=t:continue
        balance=dict(invis)
        balance['total']=-1
        for k,(l,r) in enumerate(gaps):
            root=(rr,k)
            balance[root]=1
            if l!=None:checks.append({l:1,root:-1})
            if r!=None:checks.append({r:-1,root:1})
        equal.append(balance)
    assert len(coeff)==len(checks)+len(equal) and all(type(x)==int for x in coeff)
    assert min(coeff[:len(checks)])>=0 and max(coeff[:len(checks)])>0
    s=Counter()
    for a,row in zip(coeff,checks+equal):
        for key,c in row.items():s[key]+=a*c
    assert not any(s.values())

def axis(w,d,q,r,variables):
    """Strict negative forms, equalities and polar residual products.
    Tuples here are only ordering keys needed to interpret the certificate indices."""
    rslot=w.upper().index(r)
    def vec(expr):return tuple(expr.get(x,0) for x in variables)
    lt,eq,powers=set(),set(),set()
    for t,marks,invisible,gaps in chart(w,d,q):
        z=Counter({'total':1})
        z.subtract(invisible)
        if rslot not in invisible and t in (1,2):
            negative=set(marks[:marks.index(rslot)+1])
            sign=-1 if sum(b in negative for a,b in gaps)%2 else 1
            powers.add((t,vec(z),sign,len(gaps)))
        if not t:eq.add(vec(z))
        elif len(gaps)==t:
            for j,sign in [(0,1),(1,-1)]:
                bounds=Counter(g[j] for g in gaps)
                if None not in bounds:
                    bounds.subtract(z)
                    lt.add(tuple(sign*b for b in vec(bounds)))
    for i,j in pairwise(marks):lt.add(vec({i:1,j:-1}))
    return sorted(lt),sorted(eq),sorted(powers)

def variable(h,label):return (h,label)

def weak_forms(mode,mask,hidden,anchor,h):
    # The normalized third mark has value 1 on the left and -1 on the right.
    L,R=[],[]
    for k,choice in zip(hidden,mask):
        if mode=='signs':
            if choice:
                L.append({k:-choice})
                R.append({k:choice})
        elif mode=='sectors' and choice!=-1:
            intervals=[(0,2)]*3
            if choice!=3:
                intervals[choice]=(None,0)
                intervals[(choice+1)%3]=(2,None)
            for rows,j,offset,den in [(L,h,0,1),(R,(h+1)%3,2,-1)]:
                lo,hi=intervals[j]
                if lo is not None:rows.append({k:-1,anchor:den*(lo-offset)})
                if hi is not None:rows.append({k:1,anchor:-den*(hi-offset)})
    return L,R

def system(w,d,q,r,mode,mask=()):
    """Rows are lists of signed products of affine forms. None is a constant."""
    cyclic=[c.upper() for c in w if c.upper() in d]
    assert q!=r and q in cyclic and r in cyclic
    h=cyclic.index(q)
    if mode in ('joint','sectors'):assert cyclic[(h+1)%3]==r
    anchor,=[i for i,c in enumerate(w.upper()) if c in d and c not in (q,r)]
    marks=[i for i,c in enumerate(w.upper()) if c not in (q,r)]
    hidden=[c for c in quadratic if c not in w.upper()]
    vars=marks+hidden+['total']
    def convert(expr,side):
        # For a joint certificate substitute directly into each affine form.
        if isinstance(expr,tuple):expr=dict(zip(vars,expr))
        e=Counter()
        for x,a in expr.items():
            if not a:continue
            if mode=='joint':
                if x==anchor:
                    e[None]+=a*(1 if not side else -1)
                    continue
                if side:e[None]-=a*(9 if x=='total' else 2 if x in hidden else 1)
            e[variable((h+side)%3,x)]+=a
        return e
    def mul(x,y,c=1):return [(c,convert(x,0),convert(y,1))]
    def square(x,c=1):return mul(x,x,c)
    def unit(x):return {x:1}
    def C(c):return square(unit(marks[0]),c)
    lt0,eq0,p0=axis(w,d,q,r,vars)
    lt1,eq1,p1=axis(w,d,r,q,vars)
    assert [(t,z,sign if t==2 else 0,k) for t,z,sign,k in p0]==[(t,z,sign if t==2 else 0,k) for t,z,sign,k in p1]
    strict=[mul(a,b) for a,b in product(lt0,lt1)]
    weak=[]
    equal=[mul(a,unit(b)) for a,b in product(eq0,vars)]
    equal.extend(mul(unit(b),a) for a,b in product(eq1,vars))
    equal.extend(square(unit(x))+C(-1) for x in marks[1:])
    for x in hidden:
        strict.append(square(unit(x))+C(-4))
        weak.append(square(unit(x),-1))
    for t,z,sign,k in p0:
        if t==1:equal.append(square(z)+C(-1))
        else:
            weak.append(square(z,-sign))
            if mode in ('signs','sectors') and k==2 and sign==1:
                strict.append(C(4)+square(z,-1))
    l,r=weak_forms(mode,mask,hidden,anchor,h)
    for a,b in ((l,lt1),(lt0,r),(l,r)):
        weak.extend(mul(i,j) for i,j in product(a,b))
    return strict,weak,equal

def test(systems,cert):
    rows=[(kind,row) for kind in range(3) for system_ in systems for row in system_[kind]]
    last=-1
    positive=0
    poly=Counter()
    for i,v in cert:
        assert type(i)==type(v)==int and v and last<i<len(rows)
        last=i
        kind,row=rows[i]
        if kind<2:assert v>0
        if kind==0:positive+=v
        for coeff,x,y in row:
            for a,b in product(x,y):
                monomial=frozenset((a,b))-{None}
                assert a!=b or a is None
                poly[monomial]+=coeff*x[a]*y[b]*v
    assert positive and gcd(*(v for i,v in cert))==1 and not any(poly.values())

def main():
    left=filtered()
    largest=max(abs(x) for entries in get('three_linear').values()
                for w,d,q,coeff in entries for x in coeff)
    for mode,n,want in [('pairs',132,46),('joint',1,45),('signs',73,26),('sectors',80,18)]:
        total=assignments=0
        docs=get('three_'+mode)
        for i,w,d,*args in docs:
            left.remove((i,w,d))
            if mode in ('pairs','joint'):
                if mode=='pairs':
                    q,r,cert=args
                    systems=[system(w,d,q,r,mode)]
                else:
                    cert,=args
                    poles=[c for c in w.upper() if c in d]
                    assert (i,w,poles)==(1,'AGNokIbllM',list('NOI'))
                    systems=[system(w,d,q,r,mode) for q,r in pairwise(poles+[poles[0]])]
                test(systems,cert)
                largest=max(largest,max(abs(x) for j,x in cert))
                total+=1
                continue
            if mode=='signs':
                q,r,branches=args
                branches=[[q,r,mask,cert] for mask,cert in branches]
                vals,skip=(-1,1),0
            else:
                branches,=args
                vals,skip=range(4),-1
            size=len(set(quadratic)-set(w.upper()))
            for q,r,mask,cert in branches:
                assert len(mask)==size and all(type(v)==int and (v in vals or v==skip) for v in mask)
                test([system(w,d,q,r,mode,mask)],cert)
                largest=max(largest,max(abs(x) for j,x in cert))
                total+=1
            for assignment in product(vals,repeat=size):
                assert sum(all(m==skip or m==a for a,m in zip(assignment,mask))
                           for q,r,mask,cert in branches)==1
                assignments+=1
        assert total==n and len(left)==want
        assert assignments==dict(pairs=0,joint=0,signs=272,sectors=1232)[mode]
        print(mode,len(docs),'words,',total,'identities,',assignments,'branch assignments, leaving',len(left))
    assert largest==174551915642828814
    assert sorted(left)==sorted(map(tuple,get('three_left')))
    print('Largest absolute multiplier:',largest)
    print('Representatives:',sorted(Counter(i for i,w,d in left).items()))
    print('Double letters:',sorted(Counter(d for i,w,d in left).items()))
    for row in sorted(left):print(*row)

if __name__=='__main__':main()
