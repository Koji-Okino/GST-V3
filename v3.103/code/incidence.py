"""Octic duality on rational incidence data. The columns of A are the
coefficients of the four X entries and then the moving factor velocities,
in ascending powers. Use the expansion F+sX+s^2Y throughout.
"""
import limit
from itertools import combinations
from sympy import Matrix, Poly, QQ, symbols, sympify, zeros
t = symbols('t')
def pol(x):
    x=x.as_expr() if isinstance(x,Poly) else sympify(x)
    if any(a.is_Float for a in x.atoms()):
        raise TypeError('Exact rational data required.')
    return Poly(x,t,domain=QQ)
def coeffs(p,d):
    return [p.nth(i) for i in range(d)]
def readpoly(c):
    return pol(sum(a*t**i for i,a in enumerate(c)))
def dot(a,b):
    return sum((p*q for p,q in zip(a,b)),pol(0))
def vec(v,d):
    return [readpoly(v[k*d:(k+1)*d]) for k in range(4)]
def kernel(A):
    return [Matrix(r) for r in A.to_DM().nullspace().to_Matrix().tolist()]
def rank(A):
    return A.to_DM().rank()

class Incidence:
    def __init__(self,F,blocks):
        self.F=list(map(pol,F))
        self.inf=[p.nth(9) for p in self.F]
        assert any(self.inf) and max(p.degree() for p in self.F)==9
        self.P=pol(1)
        self.blocks=[]
        self.A=zeros(54,52)
        self.crt=[]
        start=36
        row=0
        for name,c,e,fixed in blocks:
            c=pol(c)
            assert c.is_monic and c.degree()>0 and self.P.gcd(c)==pol(1)
            self.P*=c
            m=c.degree()
            assert not fixed or m==1
            i=next(j for j in range(4) if e[j])
            e=[QQ.to_sympy(QQ.convert(z)/QQ.convert(e[i])) for z in e]
            f=self.F[i]
            assert f.gcd(c)==pol(1)
            T=[(p-f*u).exquo(c) for p,u in zip(self.F,e)]
            gcd=c
            for p in T:gcd=gcd.gcd(p)
            assert gcd==pol(1)
            col=None if fixed else start
            self.blocks.append((name,c,e,i,T,col))
            for j in range(4):
                if i==j:continue
                for k in range(9):
                    w=Matrix(coeffs(pol(t**k).rem(c),m))
                    self.A[row:row+m,9*j+k]=w
                    self.A[row:row+m,9*i+k]=-e[j]*w
                if not fixed:
                    for k in range(m):
                        self.A[row:row+m,col+k]=-Matrix(coeffs((T[j]*pol(t**k)).rem(c),m))
                row+=m
            if not fixed:start+=m
        assert (row,start)==(54,52)
        for _,c,*_ in self.blocks:
            b=self.P.exquo(c)
            self.crt.append(b*b.invert(c))
        self.M=self.matrix(8)
        self.octics=[vec(w,9) for w in kernel(self.M)]
        self.tangents=kernel(self.A)
        assert len(self.octics)==len(self.tangents)+2

    def matrix(self,d):
        rows=[]
        for _,c,e,*_ in self.blocks:
            q=c*c
            v=[pol(t**j).rem(q) for j in range(d+1)]
            for k in range(q.degree()):
                rows.append([u*p.nth(k) for u in e for p in v])
        for k in (d,d-1):
            rows.append([u*int(j==k) for u in self.inf for j in range(d+1)])
        return Matrix(rows)

    def combine(self,remainders):
        assert len(remainders)==len(self.blocks)
        return dot(self.crt,remainders).rem(self.P)

    def dual(self,R):
        weights=[]
        for B,(_,c,e,i,T,col) in zip(self.crt,self.blocks):
            for j in range(4):
                if j==i:continue
                for k in range(c.degree()):
                    weights.append((B*R[j]*pol(t**k)).rem(self.P).nth(17))
        return Matrix([weights])

    def local(self,v):
        X=vec(v,9)
        for name,c,e,i,T,col in self.blocks:
            D=pol(0) if col is None else readpoly(v[col:col+c.degree()])
            Z=[(x-u*X[i]-D*y).exquo(c) for x,u,y in zip(X,e,T)]
            yield c,e,i,D,Z

    def target(self,v):
        return Matrix([a for c,e,i,D,Z in self.local(v) for j in range(4) if j!=i
                       for a in coeffs((Z[j]*D).rem(c),c.degree())])

    def obstructions(self,v):
        loc=list(self.local(v))
        return [self.combine([dot(R,Z)*D for c,e,i,D,Z in loc]).nth(17)
                for R in self.octics]

    def three(self,v,R):
        assert len(self.tangents)==1
        assert dot(R,vec(v,9)).is_zero and dot(R,self.F).is_zero
        q=[]
        for c,e,i,D,Z in self.local(v):
            value=self.F[i]*D*D*dot(R,e).exquo(c*c)
            assert (value-D*dot(R,Z)).rem(c).is_zero
            q.append(value)
        Q=self.combine(q)
        tests=[(pol(t**k)*Q).rem(self.P).nth(17) for k in range(3)]
        assert (not any(tests))==(Q.degree()<=14)
        return Q,tests

    def check(self):
        assert self.M.shape==(38,36)
        L=Matrix.vstack(*(self.dual(R) for R in self.octics))
        assert L*self.A==zeros(L.rows,52)
        assert rank(L)==L.rows==54-rank(self.A)
        for R in self.octics:
            assert dot(R,self.F).is_zero and dot(R,[p.diff() for p in self.F]).is_zero
        sextics=kernel(self.matrix(6))
        tests=self.tangents[:]
        tests += [u+v for u,v in combinations(self.tangents,2)]
        passed=0
        for v in tests:
            b=self.target(v)
            vals=self.obstructions(v)
            assert L*b==Matrix(vals)
            assert (not any(vals))==(rank(self.A.row_join(b))==rank(self.A))
            if not any(vals):passed+=1
            if len(self.tangents)==1 and len(sextics)==1:
                R=vec(sextics[0],7)
                _,values=self.three(v,R)
                assert (not any(vals))==(not any(values))
                for k,u in enumerate(values):
                    assert (self.dual([r*pol(t**k) for r in R])*b)[0]==u
        return rank(self.A),rank(self.M),len(sextics),len(tests),passed

def gst(values):
    """Build a rational incidence model after checking the GST equations."""
    import model as m
    from math import prod
    values=tuple(map(sympify,values))
    if len(values)!=16 or not all(z.is_Rational for z in values):
        raise ValueError('Supply sixteen rational coordinates.')
    for eq in m.model():
        if sum(int(a)*prod(v**k for v,k in zip(values,q[1:17])) for q,a in eq.items()):
            raise ValueError('The eighteen model equations do not hold.')
    if values[4]-values[8]-1+values[12]-values[14]==0:
        raise ValueError('Zero lambda.')
    A,B,G,K=t-values[0],t-values[1],t,t-1
    F,H,I,J,L,N,O=(t*t+u*t+v for u,v in zip(values[2::2],values[3::2]))
    z,w=A*B*F*H*K*N,A*B*F*G*J*O
    x,y=w-B*H*J*L*N,z-A*H*I*J*O
    labels=dict(zip('FGHIJKLMNO',combinations(range(1,6),2)))
    labels.update(A=(1,),B=(2,))
    def e(ch):
        return [int((i in labels[ch])!=(5 in labels[ch])) for i in range(1,5)]
    return Incidence([x,y,z,w],[(ch,c,e(ch),ch in 'GK')
                     for ch,c in zip('ABFGHIJKLNO',(A,B,F,G,H,I,J,K,L,N,O))])

def trial(obj,order=4):
    """Use the first nonzero tangent coordinate as parameter at nullity one.
    Return the first failure, or None if only the requested orders pass.
    """
    if len(obj.tangents)!=1 or order<1:raise ValueError('invalid chart')
    v,=obj.tangents
    j=next(k for k,c in enumerate(v) if c)
    v=v/v[j]
    cols=[i for i in range(52) if i!=j]
    B=obj.A[:,cols]
    indices=B.T.to_DM().rref()[1]
    assert len(indices)==51
    inv=B[list(indices),:].inv(method='DM')
    loc=[list(obj.local(v))]
    dual=Matrix.vstack(*(obj.dual(r) for r in obj.octics))
    for k in range(2,order+1):
        target=[]
        full=[]
        for b,(_,c,e,i,_,_) in enumerate(obj.blocks):
            U=[sum((loc[h-1][b][3]*loc[k-h-1][b][4][a] for h in range(1,k)),pol(0)) for a in range(4)]
            full.append(U)
            for a in range(4):
                if a!=i:target.extend(coeffs(U[a].rem(c),c.degree()))
        target=Matrix(target)
        if k==2:assert target==obj.target(v)
        W=zeros(52,1)
        sub=inv*target[list(indices),:]
        for a,index in enumerate(cols):W[index]=sub[a]
        fail=any(dual*target)
        assert fail==(obj.A*W!=target)
        if fail:return k
        Fk=vec(W,9)
        nxt=[]
        for U,(_,c,e,i,T,col) in zip(full,obj.blocks):
            D=pol(0) if col is None else readpoly(W[col:col+c.degree()])
            Z=[(x-u*Fk[i]-D*y-a).exquo(c) for x,u,y,a in zip(Fk,e,T,U)]
            nxt.append((c,e,i,D,Z))
        loc.append(nxt)
    return None
