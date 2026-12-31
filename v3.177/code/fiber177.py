"""Local signs and a separate degree-three fiber test on 111110222222333."""
from pathlib import Path
from runpy import run_path
env=run_path(str(Path(__file__).resolve().with_name("real177.py")))
V,allocations,real_parts,paths=(env[k] for k in ('V','allocations','real_parts','paths'))
from fractions import Fraction as F
def sign(z):return (z>0)-(z<0)
def r(x):return -(x-2)*(2*x-1)/(27*(2*x*x+15*x+42))
r0=r(F(-15))
samples=(F(-12), F(-11), F(-21,2), F(-9), F(-8), F(-3), F(-3,2), F(2), F(5))

def singleton_data(path):
    # Type, incoming sign of u, and epsilon times the incoming sign of Psi.
    data={}
    for t,o,u,psi in path:
        if t in ('S1','R1','S2','R2'):
            i=t[1]
            assert i in (o[0],o[-1]) and i not in data
            data[i]=(t[0],u,psi if i==o[-1] else -psi)
    assert set(data)=={'1','2'}
    return data

def local_only(path,x):
    residues={'1':-11-x,'2':-11-1/x}
    for t,o,u,psi in path:
        if t=='T345':
            eps=1 if o.index('1')>o.index('3') else -1
            if u!=-sign(x) or psi!=-eps*sign((x+1)*(x+2)*(2*x+1)):
                return False
        if t in ('S1','R1','S2','R2'):
            p=residues[t[1]]
            eps=-1 if o[0]==t[1] else 1
            if psi!=-eps*sign(p+1) or (t[0]=='R')!=(p==0):
                return False
            if t[0]=='S' and u!=-sign(p):
                return False
    return True

def fiber_only(path,x):
    # Impose only the extra conditions on r-r0. Traverse twice to close the arc.
    values={'1':r(-11-x)-r0,'2':r(-11-1/x)-r0,
            'T':-(x-2)*(2*x-1)/(27*(2*x*x+5*x+2))-r0}
    sg=None
    for t,o,u,psi in path*2:
        c=t[0]
        if c=='D':
            check=(-1 if set(o[:2])==set(t[1:]) else 1)*psi
        elif c=='T':
            check=sign(values['T'])
        elif c in 'RS' and t[1] in '12':
            check=sign(values[t[1]])
        elif c=='C':
            check=1
        elif c=='S':
            if sg: sg=-sg
            continue
        else:
            continue
        if not check or (sg and sg!=check):
            return False
        sg=-check if c=='D' else check
    return True

def search(p,n):
    known=''.join(i for i,a in zip(V,p) if a=='1')
    missing=''.join(i for i,a in zip(V,p) if a=='0')
    assert n==12 and missing in ('','1')
    memo={}; survived=set(); histories=0; total=0; eligible=0
    kept=set(); walks=0
    after_two=0
    locals_ok=[0]*len(samples)
    fibers_ok=[0]*len(samples)
    for q in allocations(n,p):
        total+=1
        tri=[t for t in q.elements() if t[0]=='T']
        exc=[t for t in q.elements() if t[0]=='F']
        assert len(tri)+len(exc)<=1
        if missing: assert tri and missing not in tri[0]
        if exc:assert known=='12345'
        uniq=''.join(i for i in known if not any(t[1]==i for t in exc))
        # In the absence of a missing label, ignore both outsiders at T.
        if tri and not missing: uniq=''.join(i for i in uniq if i in tri[0])
        if any(q['R'+i] for i in uniq):continue
        eligible+=1
        for w in real_parts(q):
            if sum(t[0] in 'BCYDXLUSHZT' for t in w)<2*len(uniq):continue
            if (uniq,w) not in memo:memo[uniq,w]=list(paths(n,w,uniq,missing))
            ok=memo[uniq,w]
            if not ok:continue
            assert (uniq,w) not in survived
            survived.add((uniq,w))
            D=sum(t[0]=='D' for t in q.elements())

            for hist in ok:
                histories+=1
                # At F the leading coefficient of Psi in its normalized frame
                # is 54 times the cube of the leading coefficient of u.
                if any(t[0]=='F' and psi!=u*(-1 if o[0]==t[1] else 1)
                       for t,o,u,psi in hist):continue
                walks+=1
                kept.add((uniq,w))
                assert D==3 and tri==['T345']
                assert all(q['D'+ij]==1 for ij in ['34','35','45'])
                # For |x|>1 the residue b' is below -10. All paths left
                # by label 2 force a>0 and a<-1 at label 1.
                data=singleton_data(hist)
                if data['2']==('S',1,1):
                    after_two+=1
                    assert data['1']==('S',-1,1)
                # Evaluate each test even if the other has failed.
                for i,x in enumerate(samples):
                    locals_ok[i]+=local_only(hist,x)
                    fibers_ok[i]+=fiber_only(hist,x)
    assert (len(kept),walks,after_two)==(15,720,12)
    assert locals_ok==[0]*9 and fibers_ok==[0,0,0,0,0,480,0,0,0]
    print('Singleton signs, before / after label 2 / after label 1:',walks,after_two,0)
    print('Samples in (12):',*(str(x) for x in samples))
    print('Local signs alone:',*locals_ok)
    print('Signs of r-r0 alone:',*fibers_ok)
    return total,eligible,len(memo),len(survived),histories,len(kept),walks
def identities():
    import sympy as sp
    x = sp.Symbol('x')
    I = -(x-2)*(2*x-1)*(x+1)
    Ps = 120*(x+1)*(10+2*x+x**2)+33*I
    Pt = 30*(x+1)*(4-x+4*x**2)+33*I
    assert sp.expand(Ps-27*(x+1)*(2*x**2+15*x+42))==0
    assert sp.expand(Pt-27*(x+1)*(2*x+1)*(x+2))==0
    assert sp.cancel(I/Ps-r(x))==0
    assert sp.cancel(r(-11-x)-r0-40*(x-4)*(13*x+107)/(7209*(2*x**2+29*x+119)))==0
    assert sp.cancel(r(-11-1/x)-r0+40*(4*x-1)*(107*x+13)/(7209*(119*x**2+29*x+2)))==0
    numerator=52*x**2+397*x+52
    assert sp.cancel(I/Pt-r0-10*numerator/(7209*(x+2)*(2*x+1)))==0
    assert numerator.subs(x,-8)>0 and numerator.subs(x,-7)<0
    assert sp.discriminant(2*x**2+29*x+119,x)==-111
    assert sp.discriminant(119*x**2+29*x+2,x)==-111
    assert F(-9)<F(-107,13)<F(-8)
    print('Leading coefficients, three sign formulas and quadratic breakpoints verified.')

if __name__=="__main__":
    identities()
    print('111110222222333',*search('111110222222333',12))
