"""Compare paper data with the contrast enumeration and verify the two reversals."""
import limit
import re
from pathlib import Path
import sympy as sp
from in131 import invisible, rows, degree, b, blocks
from restrictions131 import ring, t, w, R, z, F, G, H, L, P, Q, D, phi, f, g, h, k

def verify_table():
    tex = (Path(__file__).resolve().parents[1] / 'paper.tex').read_text('utf-8')
    displays = re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
    data = displays[4].splitlines()[2:-1]
    ids = []
    for line in data:
        number, vec, factors, deg, *vals = line.rstrip('\\').split('&')
        j = int(number)
        ids.append(j)
        assert rows[j] == tuple(map(int,vec.strip('()').split(',')))
        assert factors == invisible(j) and int(deg) == degree(j)
        assert list(map(int,vals)) == [b(j,c) for c in 'ILN']
    assert ids == [0,2,3,11,12,13,16,17,60,61,65,75,80]
    print('Thirteen printed vectors, invisible lists, residual degrees and pole sums verified.')

    marks = dict(zip(blocks,sp.symbols(' '.join(blocks))))
    A,B,F0,G0,H0,I0,J,K,M,O = [marks[c] for c in 'ABFGHIJKMO']
    marks['N'] = 0
    S,y,u,v,l = sp.symbols('S y u v l')
    res = {0:0,3:0,11:y,12:0,61:u,65:v,75:l}
    equations = [sum(marks[c] for c in invisible(j))+res[j]-S for j in res]
    answer = sp.solve(equations,[F0,I0,J,O,S,u,l],dict=True)
    assert answer == [{F0:-B-G0+K+y,I0:K+y-H0,J:A+B+2*H0-y-v,
                S:A-G0+H0+2*K+y,O:-A-B-G0-H0+K+y+v,
                u:2*A+2*B+G0+3*H0-2*K-2*y-v,l:2*A-G0+H0+K-v}]
    print('All seven root sums recovered by exact linear solution.')

def symmetry():
    # Clear z^dz R^dr after (z,R,t,w) -> (1/z,1/R,w,t).
    def flip(p,dz,dr):
        return ring.from_dict({(dz-i,dr-j,b,a):c for (i,j,a,b),c in p.terms()})
    assert flip(P,0,1)==Q and flip(Q,0,1)==P
    assert flip(D,0,2)==D and flip(phi,0,0)==phi
    assert [flip(A,2,n) for A,n in zip((F,G,H,L),(4,4,3,2))]==[G,F,-H,L]
    assert [flip(A,0,8) for A in (f,g,h)] == [g,f,h]
    assert all(p.degrees()[1:]==d for p,d in zip((f,g,h,k),
              [(8,15,13),(8,13,15),(8,14,14),(11,20,20)]))
    print('Reflection of both systems, D and Phi, and all four multidegrees verified.')
    assert sum(c*(2-w)**j*(t-2)**(2-j)*t**a*w**b
               for (_,j,a,b),c in D.terms()) == phi
    print('The cleared value of D at R0 is exactly Phi.')

if __name__ == '__main__':
    verify_table()
    symmetry()
