"""Rational circuits. Polynomials in t have ascending coefficient lists."""
import limit
import itertools, json, sys
from pathlib import Path
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[1]
class Gate:
    def __init__(self,idx):self.i=idx
    def __add__(self,b):return gate('+',self,b)
    __radd__=__add__
    def __sub__(self,b):return gate('-',self,b)
    def __rsub__(self,b):return gate('-',b,self)
    def __neg__(self):return 0-self
    def __mul__(self,b):return gate('*',self,b)
    __rmul__=__mul__
    def __truediv__(self,b):return gate('/',self,b)
    def __rtruediv__(self,b):return gate('/',b,self)
def intern(*data):
    if data not in ids:
        ids[data]=len(nodes)
        nodes.append(list(data))
    return Gate(ids[data])
def cast(n):return n if isinstance(n,Gate) else intern('int',int(n))
def gate(op,x,y):
    x,y=cast(x),cast(y)
    if op in '+*' and x.i>y.i:x,y=y,x
    if op=='-' and x.i==y.i:return cast(0)
    if op in '+*':
        for a,b in ((x,y),(y,x)):
            if nodes[a.i]==['int',0]:return b if op=='+' else a
            if op=='*' and nodes[a.i]==['int',1]:return b
    if op=='-' and nodes[y.i]==['int',0]:return x
    return intern(op,x.i,y.i)
def add(*terms):
    return [sum(x) for x in itertools.zip_longest(*terms,fillvalue=0)]
def mul(*args):
    a=[1]
    for b in args:
        r=[0]*(len(a)+len(b)-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):r[i+j]+=u*v
        a=r
    return a
def div(a,b):
    a=list(a)
    q=[]
    while len(a)>=len(b):
        v=a.pop()
        q.append(v)
        for i,w in enumerate(reversed(b[:-1]),1):a[-i]-=v*w
    return q[::-1],a
def rem(a,b):
    r=div(a,b)[1]
    return r+[0]*(len(b)-1-len(r))
def norm(a,b):
    r=rem(a,b)
    if len(b)==2:return r[0]
    c,d=r
    return c*(c-b[1]*d)+b[0]*d*d
def solve(a,b,v):
    det=a[0]*b[1]-b[0]*a[1]
    return (v[0]*b[1]-b[0]*v[1])/det,(a[0]*v[1]-a[1]*v[0])/det,det
def quad(x,y):return [x,y-x-1,1]
def model(c,z,k,d,g):
    e=8*d*k/5-(1-2*c)*g
    f=2*d*k*(1+2*c)/5+(1+c*c)*g
    m=k+d*e/2+c*z
    u,v,x,y,p,q=c+d,c-d,z+e,z-e,m+f,m-f
    a,b=u*p,1-v*q
    A,B,G,K=[-a,1],[-b,1],[0,1],[-1,1]
    I,L,W=quad(x,q),quad(p,y),[u*u*x,-1]
    def eq(n,o):
        return rem(add(mul(L,o,W),mul([2],A,B,K,n)),I)
    s,t,delta=solve(eq([-u*x,u*x],[b,-b]),eq([0,a-1],[0,v*y]),
                    [-j for j in eq(mul(G,K),mul(G,K))])
    N,O=quad(-u*x*s,(a-1)*t),quad(b*s,v*y*t)
    h0=-x*p/N[0]
    KN=mul(K,N)
    C=mul(G,KN)
    rhs=add(mul(I,L),mul([-h0],KN))
    h1,h2,delta2=solve(rem(C,O),rem(mul(G,C),O),rem(rhs,O))
    hh=[h0,h1,h2]
    jj=div(add(mul(hh,KN),mul([-1],I,L)),mul(G,O))[0]
    lam=1/h2
    H,J=[lam*h0,lam*h1,1],[lam*jj[0],lam*jj[1],1]
    T=quad(-J[0]*p/a,-sum(H)*q/(1-b))
    polys=dict(A=A,B=B,F=T,G=G,H=H,I=I,J=J,K=K,L=L,N=N,O=O)
    units=dict(a=a,one_b=1-b,delta=delta,N0=N[0],delta2=delta2,h2=h2)
    for l,r in itertools.combinations(polys,2):
        units[l+r]=norm(polys[l],polys[r])
    eqs={}
    for key,left,right in [
        ('F',mul(A,I,O),mul([-1],B,L,N)),('I',mul(J,L),mul([-1],A,T,K)),
        ('L',mul(H,I),mul([-1],G,B,T)),('N',mul(H,I),mul(G,B,T)),
        ('O',mul(J,L),mul(A,T,K))]:
        for i,h in enumerate(rem(add(left,right),polys[key])):eqs[key+str(i)]=h
    obs={l+str(i):b for l,poly in polys.items() for i,b in enumerate(poly[:-1])}
    obs['lambda']=lam
    return eqs,units,obs
def generate(chart):
    global ids,nodes
    ids,nodes={},[]
    inputs=['c','z','k']+(['d','g'] if chart=='cover' else ['h','r'])
    vals=[intern('var',n) for n in inputs]
    if chart=='cover':
        eq,un,obs=model(*vals)
    else:
        assert chart in ('d','g')
        h,r=vals[3:]
        table={'c':(vals[0],0),'z':(vals[1],0),'k':(vals[2],0),
               chart:(0,1),('d' if chart=='g' else 'g'):(0,r)}
        vec=[]
        for op,a,*rest in cover_cache['nodes']:
            if op=='int':v=cast(a),cast(0)
            elif op=='var':v=tuple(map(cast,table[a]))
            else:
                x,y=vec[a]
                u,w=vec[rest[0]]
                if op=='+':v=x+u,y+w
                elif op=='-':v=x-u,y-w
                elif op=='*':v=x*u+h*y*w,y*u+x*w
                else:
                    assert op=='/'
                    det=u*u-h*w*w
                    v=(x*u-h*y*w)/det,(y*u-x*w)/det
            vec.append(v)
        def pairs(key):
            return {l+'_'+str(i):v for l,j in cover_cache[key].items() for i,v in enumerate(vec[j])}
        eq,obs=pairs('zero'),pairs('read')
        un={'h':h}
        for name,j in cover_cache['unit'].items():
            a,b=vec[j]
            un[name]=a*a-h*b*b
    def idx(d):return {l:cast(v).i for l,v in d.items()}
    return dict(chart=chart,inputs=inputs,nodes=nodes,zero=idx(eq),unit=idx(un),read=idx(obs))
def evaluate(net,args,strict=True):
    vals=[]
    assert len(args)==5
    var=dict(zip(net['inputs'],map(F,args)))
    for op,x,*ys in net['nodes']:
        if op=='var':v=var[x]
        elif op=='int':v=F(x)
        else:
            a,b=vals[x],vals[ys[0]]
            if op=='+':v=a+b
            elif op=='-':v=a-b
            elif op=='*':v=a*b
            else:
                assert op=='/'
                v=a/b
        vals.append(v)
    def group(key):return {n:vals[i] for n,i in net[key].items()}
    u=group('unit')
    if strict and not all(u.values()):raise ZeroDivisionError('open condition')
    return group('zero'),u,group('read')
cover_cache=generate('cover')
def network(ch):return cover_cache if ch=='cover' else generate(ch)
def encode(net):return json.dumps(net,ensure_ascii=True,separators=(',',':'))+'\n'
if __name__=='__main__':
    assert sys.argv[1:] in ([],['--write'])
    for ch in ('cover','d','g'):
        net=network(ch)
        path=ROOT/'data'/('model_'+ch+'.json')
        if sys.argv[1:]:path.write_bytes(encode(net).encode())
        assert path.read_bytes()==encode(net).encode()
        print(ch,len(net['nodes']),'nodes',len(net['zero']),'zero tests',len(net['unit']),'unit tests')
