"""Exact unordered profile and label counts, by shape, degree and unreduced records."""
from common import *
from fractions import Fraction

def polynomial(row,weighted=False,stat='shape'):
 out=Counter({():1}) if stat=='shape' else Counter({0:1})
 for options in row:
  factor=Counter()
  for t in options:
   d=len(t['endpoints']);key=(() if d==1 else (d,)) if stat=='shape' else t['unreduced']
   factor[key]+=t['weight'] if weighted else 1
  nxt=Counter()
  for a,u in out.items():
   for b,v in factor.items():nxt[tuple(sorted(a+b)) if stat=='shape' else a+b]+=u*v
  out=nxt
 return out

def stats(row):
 p=polynomial(row);w=polynomial(row,True);up=polynomial(row,stat='unreduced');uw=polynomial(row,True,'unreduced')
 assert set(p)==set(w) and sum(p.values())==sum(up.values()) and sum(w.values())==sum(uw.values())
 return p,w,up,uw

def rat(a,b):
 f=Fraction(a,b);return [f.numerator,f.denominator]

def main():
 local=records();classes=disjoint_classes(local)
 original=[[local[a] for a in t+FIXED] for t in TEMPLATES]
 inter=[]
 for x,y in zip(original[0],original[1]):
  yy={t['failures']:t for t in y};same=[t for t in x if t['failures'] in yy]
  assert same and all(t['weight']==yy[t['failures']]['weight'] for t in same);inter.append(same)
 # Source III has a different forced singleton endpoint in T0 and Q11.
 assert not set(TEMPLATES[2][0])&set(TEMPLATES[0][0])
 assert not set(TEMPLATES[2][8])&set(TEMPLATES[0][8])
 summaries=[];a=Counter();b=Counter();u=Counter();v=Counter()
 for i,row in enumerate(original+[inter]):
  p,w,up,uw=stats(row);sign=-1 if i==3 else 1
  summaries.append(dict(source=['I','II','III','I_intersect_II'][i],profiles=sum(p.values()),labelled=sum(w.values()),shapes=len(p),reduced_profiles=up[0],reduced_labelled=uw[0]))
  for k,n in p.items():a[k]+=sign*n
  for k,n in w.items():b[k]+=sign*n
  for k,n in up.items():u[k]+=sign*n
  for k,n in uw.items():v[k]+=sign*n
 # A positive, disjoint decomposition independently checks inclusion-exclusion.
 aa=Counter();bb=Counter();uu=Counter();vv=Counter()
 class_sizes=[]
 for row in classes:
  p,w,up,uw=stats(row);aa.update(p);bb.update(w);uu.update(up);vv.update(uw)
  class_sizes.append(dict(profiles=sum(p.values()),labelled=sum(w.values()),shapes=len(p)))
 assert (a,b,u,v)==(aa,bb,uu,vv)
 assert set(a)==set(map(tuple,prev.load('data/upper.json')['shape_list']))
 assert len(a)==1225 and all(n>0 for n in a.values()) and all(n>0 for n in b.values())
 dp=Counter();dw=Counter();joint=set()
 for s in a:dp[prod(s)]+=a[s];dw[prod(s)]+=b[s];joint.add((len(s),prod(s)))
 assert len(dp)==158 and len(joint)==621 and max(dp)==819200
 assert sum(a.values())==822085189632000 and u[0]==1843200 and dp[1]==40585176987264 and dp[819200]==2
 assert [r['shapes'] for r in summaries]==[554,739,1066,494]
 # The nine common factors and the five-position core give a compact formula.
 common_positions=[2,3,7,12,14,15,16,17,18]
 fixed_positions=[1,4,5,10,13]
 fixed_ids=sorted([a[0] for a in FIXED]+[TEMPLATES[0][j][0] for j in fixed_positions])
 assert len(fixed_ids)==len(set(fixed_ids))==51
 assert all(all(t[j]==TEMPLATES[0][j] for t in TEMPLATES) for j in common_positions+fixed_positions)
 common_patterns=prod(len(local[TEMPLATES[0][j]]) for j in common_positions)
 assert common_patterns==265531392000 and sum(a.values())==common_patterns*3096
 summary=dict(sources=summaries,classes=class_sizes,total_profiles=sum(a.values()),total_labelled=sum(b.values()),
  reduced_profiles=u[0],reduced_labelled=v[0],shape_count=len(a),degree_count=len(dp),joint_pairs=len(joint),
  degree_one_profiles=dp[1],maximum_degree_profiles=dp[819200],common_pattern_product=common_patterns,
  common_positions=common_positions,fixed_positions=fixed_positions,fixed_ids=fixed_ids,
  probabilities=dict(profile_degree_one=rat(dp[1],sum(a.values())),labelled_degree_one=rat(dw[1],sum(b.values())),
   profile_maximum=rat(dp[819200],sum(a.values())),labelled_maximum=rat(dw[819200],sum(b.values())),
   profile_reduced=rat(u[0],sum(a.values())),labelled_reduced=rat(v[0],sum(b.values()))),
  mean_degree_profiles=rat(sum(d*n for d,n in dp.items()),sum(a.values())),
  mean_degree_labelled=rat(sum(d*n for d,n in dw.items()),sum(b.values())))
 emit('data/summary.json',summary)
 emit('data/shapes.json',[[list(s),a[s],b[s]] for s in sorted(a)])
 emit('data/degrees.json',[[d,dp[d],dw[d]] for d in sorted(dp)])
 emit('data/unreduced.json',[[j,u[j],v[j]] for j in sorted(u)])
 local_stats=[]
 for cap in CAPS:
  opt=local[tuple(cap['side'])];pp=Counter();ww=Counter();red=0
  for t in opt:pp[len(t['endpoints'])]+=1;ww[len(t['endpoints'])]+=t['weight']//BASIC;red+=not t['unreduced']
  local_stats.append(dict(id=cap['id'],side=cap['side'],patterns=len(opt),reduced=red,profile_coefficients=dict(pp),label_coefficients_over_2pow62=dict(ww)))
 emit('data/factors.json',local_stats)
 print('PASS three disjoint classes and inclusion-exclusion, all 1225 shapes, 158 degrees and 621 pairs')
 print('PASS',sum(a.values()),'profiles;',len(str(sum(b.values()))),'digits in the six-bit labelled total')
 print('PASS source III: 1066 complete shapes versus 980 from the inherited finite witness menu')

if __name__=='__main__':main()
