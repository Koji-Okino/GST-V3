"""Look up the proved comparison in the graded and split families."""
from pathlib import Path
from functools import cache
import argparse,json
@cache
def census():
    lines=(Path(__file__).resolve().parents[1]/'data/census.txt').read_text().splitlines()
    return {s[0]:s for s in map(str.split,lines)}
def compare(ideal,code,m):
    if ideal not in ('II','III'):raise ValueError('Use II or III')
    if type(m)!=int or not 0<=m<=(46 if ideal=='II' else 41):
        raise ValueError('Height outside the specified family')
    if ideal=='II':
        if code not in ('0','1'):raise ValueError('Use the single digit for row 767')
        word=('===<' if code=='0' else '>==<')
        v,h,d=447,7,4
    else:
        if code not in census():raise ValueError('Use the nine local digits in row order')
        word=census()[code][-2]
        v,h,d=448,9,17
    sign=word[min(m,len(word)-1)]
    return dict(ideal=ideal,digits=code,height=m,threshold=word.index('<'),
                comparison=f'D(443) {sign} D({v})',competitor_minus_F=h*m+d)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('ideal',choices=['II','III'])
    p.add_argument('digits')
    p.add_argument('height',type=int)
    a=p.parse_args()
    try:print(json.dumps(compare(a.ideal,a.digits,a.height),indent=2))
    except ValueError as e:p.error(str(e))
