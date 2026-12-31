"""Execute an extracted final GST v3.26 distance solver on 39 queries.

Usage: python3 -B code/compare_solver.py /path/to/v326/code/distance.py
The earlier package is read-only. Requires its code and data alongside the solver.
"""
from examples import *
import subprocess,tempfile


def check(solver):
    solver=Path(solver).resolve();histories=build()
    with tempfile.TemporaryDirectory() as tmp:
        directory=Path(tmp);requests={}
        for item in histories:
            for label,digits in [('zero',{}),('probe',PROBE)]:
                obj=dict(item['input'],digits={str(k):v for k,v in digits.items()})
                name=item['name']+'_'+label+'.json'
                path=directory/name;path.write_text(json.dumps(obj,sort_keys=True))
                requests[name]=(item,label,obj,digits)
        obj=load('examples/reordered_background.json')
        name='reordered_background_zero.json'
        (directory/name).write_text(json.dumps(obj,sort_keys=True))
        item=dict(name='reordered_background',K=421,universal=True,distance=576)
        requests[name]=(item,'zero',obj,{})
        command=[sys.executable,'-B',str(solver)]+[str(directory/n) for n in sorted(requests)]
        output=subprocess.check_output(command,text=True)
        records=[]
        for line in output.splitlines():
            name,text=line.split(' ',1);found=json.loads(text)
            item,label,obj,digits=requests[name]
            K,L,levels=lower_bound(obj,digits);distance=found['distance'];gap=distance-L
            assert K==item['K']==found['inversions']
            if item['universal']:
                assert distance==item['distance'] and gap==({'zero':41,'probe':43}[label])
            elif item['name']=='zero_only':
                assert (gap==41) if label=='zero' else (gap<43)
            elif item['name']=='probe_only':
                assert (gap<41) if label=='zero' else (gap==43)
            elif label=='probe':assert gap<43
            records.append(dict(name=item['name'],system=label,distance=distance,K=K,L=L,gap=gap,
                                minimizing_levels=[h for h,x in levels.items() if x==L]))
        assert len(records)==39
    print(json.dumps(dict(queries=39,records=records),indent=2,sort_keys=True))


if __name__=='__main__':check(sys.argv[1])
