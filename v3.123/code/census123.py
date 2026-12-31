import crosscheck121 as c
from itertools import combinations,permutations,product
from collections import Counter
def initial():
 out=set();n=0
 for i,seed in c.base.items():
  for a,b in combinations([k for k in c.quadratic if k not in seed.upper()],2):
   d=a+b
   for positions in permutations(range(1,len(seed)+2),2):
    for s in product((a,a.lower()),(b,b.lower())):
     n+=1
     w=list(seed)
     for j,v in sorted(zip(positions,s)):w.insert(j,v)
     if c.passes(w,d+d.lower()):out.add((i,''.join(w),d))
 print('total',n,'first', len(out))
 assert (n,len(out))==(48120,891)
 return out

def run():
    left=initial()
    for nm,howmany,want in [('cert',44,807),('oneaxis',83,644),('three_linear',160,450)]:
        cert=c.get(nm)
        total=0
        for k,records in cert.items():
            for z,qq,q,coeff in records:
                if len(qq)>2: continue
                assert 1<=len(qq)==len(set(qq)) and len(q)==1 and q in qq
                assert all(u in c.quadratic and z.upper().count(u)==1 for u in qq)
                assert ''.join(u for u in z if u.upper() not in qq)==c.base[int(k)]
                c.check_linear(z,qq,q,coeff)
                total+=1
        for i,w,d in list(left):
            if any(set(qq)<=set(d) and ''.join(k for k in w if k.upper() not in (set(d)-set(qq)))==z
                   for z,qq,*_ in cert[str(i)]):left.remove((i,w,d))
        assert (total,len(left))==(howmany,want)
        print(nm,total,'applicable by support size, leaving',len(left))
    assert sorted((w,d) for i,w,d in left)==list(map(tuple,c.get('two450')))
    print('Representatives:',sorted(Counter(i for i,w,d in left).items()))
    return left

if __name__=='__main__':run()
