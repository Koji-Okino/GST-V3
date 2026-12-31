"""Additional pointed orders by integer row operations and quadratic norms."""
import limit
from math import gcd
from flint import fmpz_mat
from endpoint137 import t,r,z,v,X,Y,tests,mons,ring
from corners140 import prepare,lower
from weighted141 import specialize,samples


def scale(f,i,d):
    # d^e f(...,z_i/d,...), e the degree in this variable.
    e=f.degrees()[i]
    return ring.from_dict({u:a*d**(e-u[i]) for u,a in f.to_dict().items()})


def rational(polys):
    for a,b,d,m,den,h in [(0,-2,1,2,9,7),(None,1,2,2,5,15),(None,1,3,3,0,16)]:
        inp=polys if d==1 else [(s,scale(f,3,d)) for s,f in polys]
        rows,q=prepare(inp,a,b)
        values=set()
        for c in range(3,3+m):
            layers=[[e for e in row if e[0]<h] for row in rows]
            cert=lower(specialize(layers,c,h))
            assert q+cert-den-99*(a is None)>=m,(a,b,d,q,cert,den,m)
            values.add(cert)
        print('rational',a,b if d==1 else '1/'+str(d),m,q,den,sorted(values),flush=True)


def quadratic_rows(polys,gaussian,shear,h):
    # t^2=D*t+E. The local coordinates are z and v.
    D,E=(0,-1) if gaussian else (1,1)
    A=1+2*z if gaussian else t+z
    B=t+v+(2*t*z if shear else 0)
    col={e:i for i,e in enumerate(mons(9))}
    rows=[]
    for _,f in polys:
        degree=max(i+j for a,b,k,l,i,j in f.to_dict())
        if gaussian:
            f=scale(f,2,2)
        f=f.compose(t,r,A,B,X,Y)%(t**2-D*t-E)
        terms=[]
        for (e,unused,k,l,i,j),a in f.to_dict().items():
            assert e in (0,1) and unused==0
            n=k+l*(2 if shear else 1)
            if n<h:
                terms.append((n,l,i,j,e,int(a)))
        for u,w in mons(9-degree):
            rows.append([(n,l,col[i+u,j+w],e,a) for n,l,i,j,e,a in terms])
    assert len(rows)==55
    return D,E,rows


def lift(D,E,rows,c,h):
    # Representation as an integer matrix in the basis 1,t.
    data=[[0]*(110*h) for _ in range(110)]
    for i,row in enumerate(rows):
        for n,l,k,e,a in row:
            j=110*n+k
            b=a*c**l
            if e==0:
                data[i][j]+=b
                data[55+i][55+j]+=b
            else:
                data[i][55+j]+=E*b
                data[55+i][j]+=b
                data[55+i][55+j]+=D*b
    return data


def norm_order(data):
    n=110
    total=0
    def primitive(row):
        d=gcd(*row)
        return [x//d for x in row] if d>1 else row
    while data[0]:
        data.sort(key=lambda row:max(abs(x).bit_length() for x in row[:n]))
        mat=fmpz_mat([x[:n] for x in data])
        ker,count=mat.transpose().nullspace()
        if count==0:
            break
        vec=[primitive(x) for x in ker.transpose().tolist()[:count]]
        K=fmpz_mat(vec)
        assert K*mat==fmpz_mat(count,n)
        pivots=[max(j for j,a in enumerate(x) if a) for x in vec]
        assert len(set(pivots))==count
        total+=count
        if len(data[0])==n:
            break
        tails=K*fmpz_mat([x[n:] for x in data])
        for i,x in zip(pivots,tails.tolist(),strict=True):
            data[i]=primitive(x)+[0]*n
        data=[x[:-n] for x in data]
    return total


def quadratic(polys):
    for gaussian,shear,m,d,h in [(False,False,8,3,7),(True,False,4,11,8),(True,True,6,12,9)]:
        D,E,rows=quadratic_rows(polys,gaussian,shear,h)
        l=samples([(1,1,4)] if shear else [],1,2 if shear else 1,m)
        values=set()
        for c in range(3,3+l):
            cert=norm_order(lift(D,E,rows,c,h))
            assert cert>=2*(m+d),(D,E,c,cert,m,d)
            values.add(cert)
        print('quadratic',D,E,'shear',shear,m,d,l,sorted(values),flush=True)


if __name__=='__main__':
    ps=list(tests())
    rational(ps)
    quadratic(ps)
