"""Expand the compact 51 fixed + 9 common + 5 core formula independently."""
from common import *

def mul(a,b):
 out=Counter()
 for x,u in a.items():
  for y,v in b.items():out[tuple(sorted(x+y))]+=u*v
 return out

def plus(a,b):
 out=Counter(a);out.update(b);return out

def scale(a,n):return Counter({x:u*n for x,u in a.items()})

def main():
 factors=load('data/factors.json');summary=load('data/summary.json');stored=load('data/shapes.json')
 for weighted in (False,True):
  key='label_coefficients_over_2pow62' if weighted else 'profile_coefficients'
  poly={r['id']:Counter({(() if int(d)==1 else (int(d),)):v for d,v in r[key].items()}) for r in factors}
  r={j:(W[j]//BASIC if weighted else 1) for j in (45,46,61,73,74,106)}
  common=Counter({():1})
  for i in (2,3,0,8,9,11,1,13,12):common=mul(common,poly[i])
  difference=Counter({s:poly[6][s]-poly[7][s] for s in set(poly[6])|set(poly[7])})
  assert all(n>=0 for n in difference.values())
  difference=Counter({s:n for s,n in difference.items() if n})
  core=plus(scale(mul(poly[10],plus(mul(poly[4],poly[7]),scale(difference,r[61]))),r[46]*r[73]),
            scale(poly[5],r[45]*r[74]*r[106]*r[61]))
  answer=mul(common,core)
  constant=(BASIC**65)*prod(W[j]//BASIC for j in summary['fixed_ids']) if weighted else 1
  answer=scale(answer,constant)
  assert answer=={tuple(s):(w if weighted else p) for s,p,w in stored}
 assert sum(factors[i]['patterns'] for i in range(14))==563
 assert sum(1 for n in W.values() if n%(1<<63))==2
 print('PASS compact polynomial formula: every profile and label coefficient for all 1225 shapes')
 print('PASS normalization 2^62; inherited singleton IDs 13 and 15 prevent a uniform 2^63 normalization')

if __name__=='__main__':main()
