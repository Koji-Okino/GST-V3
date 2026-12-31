"""Seven exceptional factors and three two-variable charts. All checks over Q."""
import limit
import sympy as sp
from direction126 import construct, strip, primitive, z, s as D, w
Z,V,W=sp.symbols('z D w')

def expr(t):
    return sp.Poly.from_dict({(int(a),int(b),int(e)):int(k)
                             for (a,b,e,_),k in t.to_dict().items()},Z,V,W,domain=sp.QQ).as_expr()

def exceptional():
    T=construct('main')
    a,b=2*z-1,1+z*z
    units=[b*w-a,(w-1)**2-(a-b)**2*D,1-b*b*D,w*w-a*a*D,(z*w-1)**2-(z*a-b)**2*D]
    for i,f in enumerate([z+1,z+2,z*z-2*z-2,z-3,z*z-2*z+2,z*z-z+1,z*z-z-1]):
        base=T if i==6 else T[:4]+T[6:7]
        ideal=[expr(t%f) for t in base]+[expr(f)]
        G=sp.groebner(ideal,V,W,Z,order='grevlex',domain=sp.QQ)
        v=sp.Integer(1)
        for j,h in enumerate(units,1):
            v=G.reduce(sp.expand(v*expr(h%f)))[1]
            if v==0:break
        assert v==0 and j==[3,2,2,3,3,4,5][i]
        print('Factor',str(f),'basis',len(G),'zero prefix',j)

def charts():
    for key,degs,g0 in [
        ('sum',[184,172,190],z**8*(z-1)**2*(z*z-z-1)**4*(z*z+1)**8),
        ('x',[160,172,186],z**20*(4*z*z-1)**4),
        ('p',[316,350,374],z**20*(z*z+1)**64)]:
        T=construct(key)
        A=T[:4]
        if key=='sum':A=[strip(t,z*w*(z-1)*(1+z*z)) for t in A]
        P,Q,S=[A[0].resultant(h,'w') for h in A[1:]]
        assert [f.degrees()[0] for f in (P,Q,S)]==degs
        g=primitive(P.gcd(Q).gcd(S))
        assert g==g0 or g==-g0
        print('Chart',key,'degrees',*degs,'gcd verified')
        if key=='sum':
            f=z*z-z-1
            G=sp.groebner([expr(t%f) for t in T[:4]+T[6:7]]+[expr(f)],W,Z,order='grevlex',domain=sp.QQ)
            assert G.reduce(W**2)[1]==0
            print('Zero-mean chart: w^2 has zero remainder.')
if __name__=='__main__':
    charts()
    exceptional()
