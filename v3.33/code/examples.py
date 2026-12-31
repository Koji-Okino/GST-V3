"""Thirty examples covering all retained pairs, eight record pairs and directions."""
from path_pairs import *

def build():
    both=(14,22,14,5,0);forward=(15,9,14,0,1);reverse=(14,26,14,1,0)
    requests=[(f'retained_{k:02}',both,(0,3),pair) for k,pair in enumerate(UNIVERSAL)]
    requests += [(f'record_paths_{i}_{j}',both,(i,j),(497,2,139)) for i,j in sorted(FORWARD+REVERSE)]
    requests += [('forward_only',forward,(0,3),(497,2,139)),('reverse_only',reverse,(3,0),(497,2,139))]
    out=[]
    for name,t,local,retained in requests:
        answer=realize(t,local,retained);assert answer['status']=='realized';out.append(dict(name=name,**answer))
    assert len(out)==30
    return out

if __name__=='__main__':(ROOT/'examples/histories.json').write_text(json.dumps(build(),indent=1,sort_keys=True)+'\n')
