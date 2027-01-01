from common import *
from decimal import Decimal,localcontext
from select_cover import Selector

def main():
 assert extension_factor(6)==1
 assert extension_factor(7)==(1<<3030)*3**3*31**2
 coeff=COUNTS['exception'];assert [p for p,t,n in coeff]==list(range(1,7)) and all(t==0 for p,t,n in coeff)
 for width in range(7,14):
  q=1<<(width-6)
  e=sum(n*(q*(q-1))**p*q**(45-2*p) for p,t,n in coeff)
  assert extension_factor(width)==e*q**(45*65)
 selector=Selector();summary=load('data/summary.json')
 for index in (0,summary['total_profiles']//2,summary['total_profiles']-1):
  original=selector.select(index)
  for width in (7,8,11):
   q=1<<(width-6)
   for k,r in enumerate(original['records']):
    labels=[v+(((i+1)*(k+3)+i*i)%q)*64 for i,v in enumerate(r['labels'])]
    assert len(set(labels))==45 and all(0<=x<1<<width for x in labels)
    assert prev.violations(labels,width)==frozenset(r['failures'])
   assert prev.violations(prev.labels[(20,)],width)=={139}
 rows=[]
 for width in range(6,10):
  n=summary['total_labelled']*extension_factor(width)
  with localcontext() as c:
   c.prec=16;approx=f'{Decimal(n):.12E}'
  rows.append(dict(width=width,digits=len(str(n)),approximation=approx,factor=extension_factor(width)))
 emit('data/widths.json',rows)
 print('PASS width law at 7 through 13 and high-bit witnesses at 7, 8 and 11')

if __name__=='__main__':main()
