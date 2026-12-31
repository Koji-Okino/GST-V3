"""Construct and replay both routes in Figure 3 for a specified background.
Each step is [position, source vertex, target vertex].
Each swap uses a zero-based offset. A rule includes its row and path sides.
"""
from check import *
from functools import lru_cache
P=paths(584,443)
Q=paths(383,302)
book=rules({767:1})
row_id={}
for i,rec in enumerate(bridges):
    sides=options[i][int(i==767)] if i in options else rec['sides']
    for side in sides:row_id[tuple(side)]=i
A,B=6,7
X,Y=2,3
spec={X:(441,432),Y:(273,36),A:(584,443),B:(383,302)}
src=read('parent/data/sources.json')['II']
assert all(src[k]==v[0] for k,v in spec.items())
assert paths(*spec[X])==(spec[X],) and paths(*spec[Y])==(spec[Y],)
assert Q[164][1]==381 and Q[284][6]==356
H=defaultdict(set)
for p in Q:
    for x,y in zip(p,p[1:]):H[x].add(y);H[y].add(x)
assert bfs(381,H)[356]==7
def metrics(T):
    ed=segments(T,book);G=defaultdict(set)
    for i,j in ed:G[i].add(j)
    return ed,G
E,U=metrics(P)
K,VV=metrics(Q)
D=bfs(284,VV)
assert max(max(bfs(i,VV).values()) for i in range(len(Q)))==D[164]==17
assert min(bfs(0,U)[i] for i in (4,5,6))==4
assert all(i==j or j in U[i] for i,j in zip([0,1,2,8],[1,2,8,5]))
F=7*2+1+17
assert F==32
def steps(k,p):return [(k,x,y) for x,y in zip(p,p[1:])]
G=steps(X,spec[X])+steps(Y,spec[Y])
T=steps(A,P[0])
b1,b2=steps(B,Q[164]),steps(B,Q[284])
end=b2[:6]+T+G[::-1]+b2[6:]
def initial(a):return b1[:1]+G[:a]+T[:1]+G[a:]+T[1:]+b1[1:]
def apply(w,mv):
    w=w[:];op,i,*r=mv
    assert 0<=i<len(w)
    if op=='swap':
        assert not r and w[i][0]!=w[i+1][0]
        w[i],w[i+1]=w[i+1],w[i]
    else:
        assert op=='rule'
        k,row,u,v=r;u=tuple(u);v=tuple(v)
        assert row_id[u]==row and book[u]==v and u[0]==v[0] and u[-1]==v[-1]
        assert w[i:i+len(u)-1]==steps(k,u)
        w[i:i+len(u)-1]=steps(k,v)
    return w
class Plan:
    def __init__(self,w):self.w=w[:];self.ops=[]
    def use(self,mv):self.w=apply(self.w,mv);self.ops.append(mv)
    def left(self,test):
        # Stable partition. Move steps satisfying test to the front.
        for j in range(len(self.w)):
            if test(self.w[j][0]):
                while j>0 and not test(self.w[j-1][0]):
                    self.use(['swap',j-1]);j-=1
    def edit(self,k,p,q,abc):
        a,b,c=abc
        s=p[a:b+1];t=q[a:c+1]
        at=[j for j,x in enumerate(self.w) if x[0]==k][a]
        self.use(['rule',at,k,row_id[s],list(s),list(t)])
    def middle(self):
        # B first, then X,Y. Keep A fixed if it is outside this background.
        j=164
        while j!=284:
            x=min(i for i in VV[j] if D[i]==D[j]-1)
            self.edit(B,Q[j],Q[x],K[j,x]);j=x
        at=[i for i,x in enumerate(self.w) if x[0]==X][0]
        assert self.w[at+1][0]==Y
        self.use(['swap',at])
    def undo(self,other):
        for mv in reversed(other.ops):
            if mv[0]=='rule':
                _,i,k,row,s,t=mv
                mv=['rule',i,k,row,t,s]
            self.use(mv)
def route(w,short):
    a=Plan(w)
    if not short:
        a.left(lambda k:k==B)
        return a
    walk=[0,1,2,8,5]
    @lru_cache(None)
    def cost(t,j):
        if t==4:return abs(j-3)
        l,b,c=E[walk[t],walk[t+1]]
        if j<=l:return cost(t+1,j)
        if j>=b:return cost(t+1,j+c-b)
        return min(j-l+cost(t+1,l),b-j+cost(t+1,c))
    assert [cost(0,j) for j in range(8)]==[3,3,2,1,0,1,2,3]
    for t,(i,j) in enumerate(zip(walk,walk[1:])):
        l,b,c=E[i,j];directions=[];cut=0
        for x in a.w:
            if x[0]==A:cut+=1
            elif l<cut<b:directions.append((x,cut,cut-l+cost(t+1,l)<=b-cut+cost(t+1,c)))
        for left in [True,False]:
            for x,k,go in directions if left else reversed(directions):
                if go!=left:continue
                for _ in range(k-l if left else b-k):
                    offset=a.w.index(x)-int(left)
                    assert a.w[offset+int(not left)][0]==A
                    a.use(['swap',offset])
        a.edit(A,P[i],P[j],E[i,j])
    for x in [s for s in a.w if s[0]!=A]:
        while sum(y[0]==A for y in a.w[:a.w.index(x)])>3:
            a.use(['swap',a.w.index(x)-1])
    for x in reversed([s for s in a.w if s[0]!=A]):
        while sum(y[0]==A for y in a.w[:a.w.index(x)])<3:
            a.use(['swap',a.w.index(x)])
    assert a.w[:3]+a.w[-3:]==steps(A,P[5])
    return a
def generate(a,short):
    src=route(initial(a),short);dst=route(end,short)
    if short:
        # Group B inside the background block on each side.
        for pl in (src,dst):
            while True:
                i=next((i for i in range(len(pl.w)-1) if pl.w[i][0] in (X,Y) and pl.w[i+1][0]==B),None)
                if i is None:break
                pl.use(['swap',i])
        src.middle()
    else:
        src.left(lambda k:k in (B,A));src.middle()
    assert src.w==dst.w
    src.undo(dst)
    assert src.w==end
    return src.ops
if __name__=='__main__':
    file=root/'data/height9.json'
    obj={'nonzero_digits':{'767':1},'varying_intervals':spec,'other_positions':'equal at source',
         'Fstar':F,'target':end,'cases':[{'a':a,'initial':initial(a),'long':generate(a,False),'short':generate(a,True)} for a in (2,1,0)]}
    text=json.dumps(obj,ensure_ascii=True,separators=(',',':'))+'\n'
    if '--write' in sys.argv:file.write_text(text)
    assert file.read_text()==text
    data=json.loads(file.read_bytes())
    def replay(x,kind):
        a=x['a'];w=list(map(tuple,x['initial']));assert w==initial(a)
        lengths={7}
        for mv in x[kind]:
            w=apply(w,mv);lengths.add(sum(s[0]==A for s in w))
        assert lengths==({6,7} if kind=='short' else {7}) and w==end==list(map(tuple,data['target']))
        return len(x[kind])
    for case in data['cases']:
        a=case['a']
        s,t=replay(case,'long'),replay(case,'short')
        assert (s,t)==(93+a,94)
        print('PASS a',a,'long',s,'short',t,'distance',min(s,t))
    print('PASS six traces, 564 moves, F* 32, D443 94, D447 99')
