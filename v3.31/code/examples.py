"""Build selected actual histories and compare their distances with GST v3.26."""
from model import *
from query import classify
from verify import read_certificate
from floors import floors
import subprocess,tempfile,sys

PROBE={626:1,725:1,756:2}


def build():
    lookup=dict(read_certificate());requests=[]
    for index,(v,p,q) in enumerate(UNIVERSAL):
        requests.append((f'pair_{index:02}',(14,22,14,5,0),(v,p,q)))
    for z in range(13):requests.append((f'tradeoff_{z:02}',(26,14,8+(z+1)//2,0,z),(497,2,139)))
    for name,t in [('balanced',(20,21,20,0,0)),('boundary_A_only',(21,20,19,0,2)),('boundary_B_only',(19,20,19,2,0))]:
        requests.append((name,t,(497,2,139)))
    out=[]
    for name,t,(v,p,q) in requests:
        choices=lookup[t];marks=marks_from_choices(choices,v,p,q);verify_marks(marks,t,v,p,q)
        obj=actual_history(marks,v,p,q);answer=classify(obj);assert answer['universal']
        out.append(dict(name=name,profile=t,pair=[v,p,q],input=obj,
                        marks=[[*mark,n] for mark,n in sorted(Counter(marks.values()).items())],
                        K=answer['inversions'],distance=answer['distance_in_every_system'],
                        changed_background_records=[int(k) for k,x in obj['intervals'].items() if k!='6' and x[2]!=x[3]]))
    assert len(out)==36
    return out


def lower(item,digits):
    v,p,q=item['pair'];T=paths(571,v);E=edits(T,book(digits));G=[[] for _ in T]
    for x,y in E:G[x].append(y)
    D={(p,len(T[p])-1):0};queue=list(D)
    for x,h in queue:
        for y in G[x]:
            key=y,min(h,len(T[y])-1)
            if key not in D:D[key]=D[x,h]+1;queue.append(key)
    R=floors(T)
    bounds={h:item['K']+r+sum(n*R[h][T[p][i]][T[q][j]] for i,j,n in item['marks']) for (x,h),r in D.items() if x==q}
    return min(bounds.values())


def compare(solver,items=None):
    items=build() if items is None else items
    with tempfile.TemporaryDirectory(prefix='gst331_queries_') as temp:
        directory=Path(temp);queries={}
        for item in items:
            for system,digits in [('zero',{}),('probe',PROBE)]:
                obj=dict(item['input'],digits={str(k):v for k,v in digits.items()});name=item['name']+'_'+system+'.json'
                (directory/name).write_text(json.dumps(obj,sort_keys=True));queries[name]=(item,system,digits)
        result=subprocess.check_output([sys.executable,'-B',str(Path(solver).resolve())]+[str(directory/n) for n in sorted(queries)],text=True)
        rows=[]
        for line in result.splitlines():
            name,output=line.split(' ',1);answer=json.loads(output);item,system,digits=queries[name]
            bound=lower(item,digits)
            assert answer['distance']==item['distance'] and answer['inversions']==item['K']
            gap=answer['distance']-bound;assert gap==({'zero':41,'probe':43}[system])
            rows.append(dict(name=item['name'],system=system,distance=answer['distance'],K=item['K'],L=bound,gap=gap))
    assert len(rows)==72
    return dict(queries=72,records=rows)


if __name__=='__main__':
    if sys.argv[1]=='build':(ROOT/'examples/histories.json').write_text(json.dumps(build(),indent=1,sort_keys=True)+'\n')
    else:
        result=compare(sys.argv[1]);print(json.dumps(result,indent=2,sort_keys=True))
