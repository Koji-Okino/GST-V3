"""Look up the global maximum, its local pairs, or one proposed pair."""
import argparse
from spectrum import *
def query(word):
    if word not in WORDS:raise ValueError('Expected six digits in ranges 4,4,2,2,2,4, starting at zero')
    P=read_pairs(ROOT/'results/candidates.csv')
    i=WORDS.index(word)
    z=(ROOT/'results/scores.bin').read_bytes()[i*len(P):(i+1)*len(P)]
    assert len(z)==len(P)==2547 and max(z)==lookup(word)
    return max(z),P,z
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('digits',help='digits for rows 626 689 725 736 745 756')
    ap.add_argument('--list',action='store_true',help='list all maximizing pairs')
    ap.add_argument('--pair',nargs=3,type=int,metavar=('V','P','Q'),help='test paths P and Q on 571 to V')
    args=ap.parse_args()
    if args.digits not in WORDS:ap.error('digits must match [0-3][0-3][01][01][01][0-3]')
    g,P,z=query(args.digits)
    info=dict(digits=args.digits,rows=KEYS,maximum=g,eligible=z.count(g),
              universal_example=dict(interval=[571,497],paths=[2,139],r5=52-g,L=575-g,d=575))
    if args.list:
        info['pairs']=[p[:3] for p,x in zip(P,z) if x==g]
    if args.pair:
        v,p,q=args.pair
        if v not in (530,497,489,479,443) or not (0<=p<len(paths(571,v)) and 0<=q<len(paths(571,v))):
            ap.error('use valid path indices on one of the five intervals')
        a,b=sorted((p,q))
        j=next((k for k,r in enumerate(P) if r[:3]==(v,a,b)),None)
        if j is None or z[j]<39:
            info['pair']=dict(maximum_at_most=39,eligible=False)
        else:
            v,p,q,h,rho,t,i,k=P[j]
            info['pair']=dict(maximum=z[j],eligible=z[j]==g,paths=[p,q],level=h,
                r=41+t-z[j],t=t,marks=[[1,k,20],[i,1,21]])
    print(json.dumps(info,sort_keys=True))
if __name__=='__main__':main()
