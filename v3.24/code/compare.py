"""Read the v3.24 conditional maxima and all-background comparisons."""
from pathlib import Path
from functools import cache
import json, argparse

ROOT=Path(__file__).resolve().parents[1]

@cache
def data():
    return json.loads((ROOT/'data/focal.json').read_bytes())['digits']

@cache
def signs():
    return {a[0]:a[-2] for a in map(str.split,(ROOT/'parent/data/census.txt').read_text().splitlines())}

def result(ideal,digits,m,pair=None,F=None):
    if ideal not in ('II','III') or type(m)!=int or not 0<=m<=(46 if ideal=='II' else 41):
        raise ValueError('II permits heights 0..46, III permits 0..41')
    if F is not None and (type(F)!=int or F<0): raise ValueError('F* must be a nonnegative integer')
    out=dict(ideal=ideal,digits=digits,m=m)
    if ideal=='III':
        if digits not in signs() or pair is not None:raise ValueError('Use nine valid digits in III and omit --pair')
        word=signs()[digits]
        out.update(competitor=448,competitor_minus_Fstar=9*m+17,sign=word[min(4,m)],threshold=word.index('<'))
    else:
        if digits not in ('0','1'):raise ValueError('Use one digit for row 767')
        entries=data()[int(digits)]['pairs']
        if pair is not None and (len(pair)!=2 or any(type(x)!=int or not 0<=x<=9 for x in pair)):
            raise ValueError('Focal path indices are 0..9')
        def bound(x):return min(7*m+x['d'],6*m+x['r'])
        top=max(map(bound,entries))
        gap=7*m+4-top
        out.update(competitor=447,competitor_minus_Fstar=7*m+4,D443_minus_Fstar=top,
                   gap_447_minus_443=gap,threshold=3,sign='<' if gap>0 else '>' if gap<0 else '=',
                   maximizing_pairs=[x['pair'] for x in entries if bound(x)==top])
        if pair is not None:
            x=next(x for x in entries if x['pair']==sorted(pair))
            out.update(pair=x['pair'],d=x['d'],r=x['r'],conditional_minus_Fstar=bound(x))
    if F is not None:
        out['Fstar']=F
        for k in ('competitor_minus_Fstar','D443_minus_Fstar','conditional_minus_Fstar'):
            if k in out:out[k.removesuffix('_minus_Fstar')+'_diameter' if k.startswith('competitor') else k.removesuffix('_minus_Fstar')]=out[k]+F
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('ideal',choices=['II','III'])
    ap.add_argument('digits')
    ap.add_argument('m',type=int)
    ap.add_argument('--pair',type=int,nargs=2)
    ap.add_argument('--Fstar',type=int,help='Optional previously computed effective background term')
    args=ap.parse_args()
    try:print(json.dumps(result(args.ideal,args.digits,args.m,args.pair,args.Fstar),indent=2))
    except ValueError as exc:ap.error(str(exc))
