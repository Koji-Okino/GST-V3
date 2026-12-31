"""Supplement to Section 2. Reverse the traversals, then eliminate without the y=x^2 substitution."""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).with_name("limit.py")))

# Generate real multiplicities at each split directly. N represents a nonreal singleton pair.
from itertools import product, combinations,permutations
from functools import lru_cache
from collections import Counter
pairs=[''.join(p) for p in combinations('12345',2)]
A,B='111222422422332','111224422422330'
def generate(profile,branch):
    alloc=dict(zip(pairs,map(int,profile[5:])))
    packets=[{'13':'DD','23':'DD'}] if profile==B else [{'34':'DD','35':'DD'},{'34':'X','35':'DD'},{'34':'DD','35':'X'}]
    for pack in packets:
        if branch=='split' and pack['35']!='X':continue
        for c in (pairs if branch=='double' else [None]):
            opts=[]
            for pair in pairs:
                res=alloc[pair]-len(pack.get(pair,''))-2*(c==pair)
                opt=[]
                for nr in range(res,-1,-2):
                    marks=['B'+pair]*nr+['C'+pair]*(pair==c)
                    if pack.get(pair)=='DD':opt.extend([marks,marks+['D'+pair]*2])
                    elif pack.get(pair)=='X':opt.append(marks+['X'+pair])
                    else:opt.append(marks)
                opts.append(opt)
            for block in product(*opts):
                seq=sum(block,[])
                if sum(t.startswith('D') for t in seq)==2*list(pack.values()).count('DD'):continue
                if branch=='split' and (seq.count('B12')!=2 or seq.count('B45')!=2):continue
                if branch=='mixed' and (seq.count('D13')!=2 or seq.count('B13')!=2):continue
                if branch=='last' and any(t[1:] in {'13','23'} for t in seq):continue
                for opt4,opt5 in product(['S','W','R','N'],repeat=2):
                    reg=(opt4=='R')+(opt5=='R')+(c is not None)
                    if reg>1:continue
                    single=['S1','S2','S3']+['Z']*(1-reg)
                    for num,k in zip('45',[opt4,opt5]):
                        single+=dict(S=['S'+num]*2,W=['W'+num],R=['R'+num,'S'+num],N=[])[k]
                    if len(seq)>sum(t[0] in 'SZ' for t in single):continue
                    yield tuple(sorted(seq+single))

# Undo each reflection, reconstructing the incoming signs from the outgoing ones.
@lru_cache(None)
def stepback(after,u,psi,event):
    k=event[0]
    if k=='Z':return after,-u,psi
    u0= -u if k in 'SBCDX' else u
    psi0= -psi if k in 'SRBX' else psi
    which=event[1:]
    if set(which)==set(after[:len(which)]):
        L,R=after[:len(which)],after[len(which):]
        eps=-1
    elif set(which)==set(after[-len(which):]):
        L,R=after[-len(which):],after[:-len(which)]
        eps=1
    else:return
    if len(which)==2 and u0>0:return
    if k in 'BX':L=L[::-1]
    if k in 'SBRDX':R=R[::-1]
    if k=='S':
        if u0==-1 and psi0!=-eps:return
        if which in '123' and (u0!=1 or psi0!=eps):return
    return L+R if eps==-1 else R+L,u0,psi0
def walks(row):
    def back(o,u,p,W,R):
        if not W:
            if (o,u,p)==('1'+tail,-1,1):yield R
            return
        for k,x in enumerate(W):
            if k and x==W[k-1]: continue
            nxt=stepback(o,u,p,x)
            if nxt:yield from back(*nxt,W[:k]+W[k+1:],R+[(x,*nxt)])
    W=tuple(t for t in row if t!='S1')
    for turns in permutations('2345'):
        tail=''.join(turns)
        yield from back(tail+'1',1,1,W,[])
def extra(w):
    if not any(t[0]=='R' or (t[0] in 'SZ' and u<0) for t,o,u,p in w):return False
    for label in '45':
        vals=[]
        for t,o,u,p in w:
            if t[1:]!=label or t[0] not in 'RS':continue
            eps=1 if o[-1]==label else -1
            if t[0]=='R' and p==eps:return False
            vals.append(t[0]=='S' and p==eps and u==1)
        if vals and not any(vals):return False
    return True

# Count zeros and poles inside and outside the interval between the two critical points.
def degreecheck(w):
    tags=[t for t,o,u,p in w]+['S1']
    for i,j in ('12','21'):
        a,b=[k for k,t in enumerate(tags) if t=='S'+j or t[0] in 'RZ']
        for uv in ('45','54'):
            points={k for k,t in enumerate(tags) if t in ('B3'+uv[0],'B'+i+uv[1])}
            if abs(2*len(points & set(range(a+1,b)))-len(points))!=1:return False
    return True
for profile,branch in [(A,'double'),(B,'double'),(A,'split'),(B,'mixed'),(B,'last')]:
    multis=set(generate(profile,branch))

    q=Counter()
    config=Counter()
    for row in multis:
        for w in walks(row):
            q['raw']+=1
            if branch=='double' and not any(t[0]=='S' and u<0 for t,o,u,p in w):continue
            q['basic']+=1
            if branch!='last':raise ValueError(row,w)
            if not extra(w):continue
            q['extra']+=1
            if not degreecheck(w):continue
            q['winding']+=1
            config[tuple(z for z in row if z[0]=='B')]+=1
    if branch=='last':
        assert len(multis)==315 and q=={'raw':1156,'basic':1156,'extra':232,'winding':200}
        assert len(config)==12
        for pair in ('14','15','24','25'):
            base=['B'+pair]*2+['B34','B35']
            for suffix,count in (([],6),(['B12']*2,38),(['B3'+pair[1]]*2,6)):
                assert config[tuple(sorted(base+suffix))]==count
        print("Reverse walks (46) matched 315 multisets, 1156/232/200 paths, 12 labelled patterns.")
    else:
        n,raw={(A,'double'):(2224,688),(B,'double'):(950,400),
               (A,'split'):(14,0),(B,'mixed'):(15,0)}[profile,branch]
        assert len(multis)==n and q['raw']==raw and not q['basic']
        extra_text = str(raw)+" before positive residue test, " if branch=="double" else ""
        print("Reverse walks (33)",profile,branch,n,"multisets,",extra_text+"0 left.")


# Reconstruct the quotient by matching the values at b after multiplying through.
from math import comb
import flint
from itertools import combinations
from functools import reduce
ctx=flint.fmpq_mpoly_ctx.get(['x','h','t','m','r'])
x,h,t,m,r=ctx.gens()
def gcdall(ls):
    return reduce(lambda u,v:u.gcd(v),ls)
def quartic(a,b,W,M):
    Mb=M.compose(x,h,b,m,r)
    Wb=W.compose(x,h,b,m,r)
    numerator=((b-a)*Wb)**2*M**3-Mb**3*((t-a)*W)**2
    # remove parameter-only factor introduced by cross multiplication
    Q,rem=divmod(numerator,(t-b)**2)
    assert not rem
    return Q/(Wb**2)
def normquad(a,b):
    V=b*b+h+2*b*(b-a)
    return V*(t-b)*(t+b-2*a/3)+(3*b-a)*(b-a)*(b*b+h)
def powers(expr):
    ls=[ctx.constant(0) for j in range(9)]
    for (k,l,z,i,j),val in expr.terms():
        ls[int(z)]+=val*x**int(k)*h**int(l)*m**int(i)*r**int(j)
    return ls
def odd(expr):
    ls=powers(expr)
    assert not ls[7]
    return ls[1:6:2][::-1]

# Taylor coefficients of the even part about -h, with factorials removed.
def even(expr):
    ls=powers(expr)[::2]
    u,v,w,z=[sum(val*(-h)**(i-j)*comb(i,j) for i,val in enumerate(ls) if i>=j) for j in range(4)]
    return u,8*u*w-3*v**2,16*u*u*z-v**3
a,b=x+1,x-1
W=t*t+h
d=quartic(a,b,W,normquad(a,b))
e=quartic(b,a,W,normquad(b,a))
p=d*e
u,v,w=[z/x for z in odd(p)]
D4=u.resultant(v,'h').gcd(u.resultant(w,'h'))

assert D4==(x*x-4)**9*(x*x-1)**19
u,v,w=even(p.subs({'x':0}))
assert (u % v.gcd(w)).is_zero()
d2=(64*(t*t-2*t+r)**3-(r-1)**3*(t-3)**2*(t*t+3)**2)/(t-1)**2
e2=e.subs({'x':2,'h':3})
assert gcdall(odd(d2*e2)+list(even(d2*e2)[1:])).is_one()
print('Direct quartic cross products over QQ, D=4, generic and exceptional gcd tests passed.')
T=(t-b)*W
N=T+m*(t-a)**2*(t+2*a-b)
ee=(N**2-T**2)/(m*(t-a)**2)
disc=N.discriminant('t')/(m+1)
G=[f.resultant(g,'m') for f,g in list(combinations(odd(d*ee)+[disc],2))[:-1]]

D2=gcdall([G[0].resultant(f,'h') for f in G[1:]])

assert D2==x**3*(x-2)**36*(x-1)**13*(x+1)**58
assert gcdall([f.subs({'x':0}) for f in G])==(h+5)*(h-flint.fmpq(1,7))**2
p=(d*ee).subs({'x':0,'h':flint.fmpq(1,7)})
assert gcdall(odd(p)+list(even(p)[1:])).is_one()
print('Direct quartic cross products over QQ, D=2, generic and x=0 gcd tests passed.')
special={'x':2,'h':3}
f,g,j=odd(d2*ee.subs(special))
L=f.resultant(g,'m')
R=f.resultant(j,'m')
assert L.degrees()[-1]==R.degrees()[-1]==6 and L.gcd(R).is_one()
print("D=2 at x=2, h=3. Two coprime sextics using only f,g,j.")
