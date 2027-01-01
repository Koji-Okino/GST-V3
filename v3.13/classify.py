"""Query a family up to the sharp bound. IDs are zero-based and distinct."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
from tables import witnesses,extensions
from family import family,violations
import argparse,json

def classify(ids,mode='any'):
    if mode not in ('six','any'):raise ValueError('Choose six or any')
    S=set(ids)
    if len(S)!=len(ids) or not all(type(i) is int and 0<=i<140 for i in S):raise ValueError('Provide distinct cell IDs from 0 to 139')
    limit=37 if mode=='six' else 38
    if len(S)>limit:raise ValueError('Outside the proven size bound for this mode')
    I,rows=witnesses()
    for j,(v,b,bad) in enumerate(rows):
        if (mode=='any' or b==6) and S.isdisjoint(bad):
            return dict(status='compatible',table=j,bits=b,labels=v)
    expected=S|{139} if mode=='six' else S
    index=next(i for i,p in enumerate(extensions()) if p|I==expected)
    return dict(status='incompatible',catalogue_id=index,mode=mode)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',choices=['six','any'])
    ap.add_argument('ids',nargs='*',type=int)
    a=ap.parse_args()
    try:print(json.dumps(classify(a.ids,a.mode)))
    except ValueError as e:ap.error(str(e))
