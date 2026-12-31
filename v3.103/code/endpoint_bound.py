"""Check substituted degrees for the two finite tangent levels."""
from lifted import *
from pathlib import Path

def main():
    zz=h+i-f+b
    ss=j+l-f+a+1
    z=coeff(H*I-B*F*G-L*zz*t,2)+zz*t
    s=coeff(J*L-A*F*K-I*ss*t,2)+ss*t
    cg=-I0-i
    cq=val(L,1)-val(L.diff(t),1)
    tg=-Q*n-2*N0-h*I0
    tq=P*val(O.diff(t),1)+2*val(O,1)-val(J.diff(t),1)*val(L,1)
    dg=la*L0*Q*cg**2+2*H0*cg*tg+tg**2
    dq=-la*val(I,1)*P*cq**2+2*val(J,1)*cq*tq+tq**2
    ng=L0*Q*coeff(la*I**2-K*N*z,2)
    nq=val(I,1)*P*coeff((-G*O*s-la*L**2).compose(t,t+1),2)
    assert list(map(deg,(ng,dg,nq,dq)))==[5]*4
    print('Substituted tangent numerators and denominators have degree five.')
    path=Path(__file__).resolve().parent.parent/'data'/'survivors.txt'
    words=[x.split()[-1].upper() for x in path.read_text().splitlines() if x]
    assert len(words)==48 and all(set(x).isdisjoint('HJ') for x in words)
    print('All 48 input orders omit both H and J.')
if __name__=="__main__":
    main()
