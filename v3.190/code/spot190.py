"""Spot-check H entries by expanding centered factors in Python."""
from pathlib import Path
import os, sys, subprocess, tempfile
src=Path(__file__).resolve().parent
sys.path.insert(0,str(src))
import limit
from functools import cache
from math import comb
from collections import defaultdict
P=65521
harness=r'''
#include "moments.hpp"
int main(int argc,char **argv){
  int h=atoi(argv[1]);
  init(24+h);
  triple t;
  while(cin>>t.e>>t.m>>t.q>>t.i>>t.j>>t.k>>t.r){
    V v=evalf(t,24+h);
    for(int w:{23,24}){
      VV H=matids(w,min(t.e,9),h);
      int count,i,j;
      cin>>count;
      while(count--){
        cin>>i>>j;
        cout<<v.at(H.at(i).at(j))<<'\n';
      }
    }
  }
  assert(cin.eof());
}
'''

def parts(d,b,a=2):
    if d==0:yield ()
    for j in range(a,min(d,b)+1):
        for u in parts(d-j,b,j):yield (j,)+u

@cache
def expand(t):
    # Multiply out the individual centered factors. Parts >9 stay raw.
    A={():1}
    for d in t:
        B=defaultdict(int)
        for j in range(d+1) if d<=9 else [d]:
            c=(-1)**(d-j)*comb(d,j)
            for v,x in A.items():
                B[tuple(sorted(v+(j,))) if j>1 else v]+=c*x
        A=B
    return A

def evaluator(e,m,r):
    N=e*m
    @cache
    def G(t):
        if not t:return 1
        # Apply the normalized identity to the middle part.
        i=len(t)//2
        h=t[i]-1
        b=t[:i]+t[i+1:]
        a=(N+r-h*(e+m))*G(tuple(sorted(b+(h,))) if h>1 else b)
        for j in range(1,h):
            a+=N*G(tuple(sorted(b+tuple(k for k in (j,h-j) if k>1))))
        for j,d in enumerate(b):
            a-=d*G(tuple(sorted(b[:j]+b[j+1:]+(d+h,))))
        return a*pow(r-sum(t)+1,-1,P)%P
    def evaluate(t):
        return sum(c*G(u) for u,c in expand(t).items())%P
    return evaluate

def check(exe,h,samples):
    data=[]
    expected=[]
    rows=[t for d in range(h+1) for t in parts(d,h)]
    tests=[(),(2,2,3),(2,3,4),(2,)*(h//2),(h,)]
    for v in samples:
        e,m,q,i,j,k,r=map(int,v[:7])
        assert e*i+m*j==r==e*m-e-m-q
        evaluate=evaluator(e,m,r)
        data.append(' '.join(v[:7]))
        for w in (23,24):
            cols=list(parts(w,min(e,9)))
            assert len(cols)==int(v[w-15])
            idx=[0,len(cols)//3,len(cols)//2,len(cols)-1]
            data.append(str(len(tests)*len(idx)))
            for b in tests:
                for z in idx:
                    data.append(f'{rows.index(b)} {z}')
                    expected.append(evaluate(b+cols[z]))
    got=subprocess.check_output([exe,str(h)],text=True,input='\n'.join(data)+'\n')
    assert list(map(int,got.split()))==expected
    return len(expected)

def main():
    cases={}
    for line in (src.parent/'results/fifth190.tsv').read_text().splitlines()[1:]:
        v=line.split()
        if v[7] in ('H17','H20'):cases.setdefault(int(v[0]),v)
    samples=[cases[e] for e in (6,7,8,9,38)]
    n=0
    with tempfile.TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/'spot')
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O0','-I',str(src),
                        '-x','c++','-','-o',exe],input=harness,text=True,check=True)
        # Both stages contain this same initial set of rows.
        n=check(exe,12,samples)
    assert n==200
    print('H17 and H20, e = 6, 7, 8, 9, 38. Rows of weight at most 12. Matched',n,'entries modulo',P)

if __name__=='__main__':main()
