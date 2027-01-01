"""Exact single-cell deletion classification; default compares all evidence bytes."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import json,sys
from pathlib import Path
from cells import hidden_problem
from prefix_search import search
ROOT=Path(__file__).resolve().parent


def dump(data):
    return (json.dumps(data,sort_keys=True,separators=(',',':'))+'\n').encode()


def name(record):
    _,t,d,final=record
    return f'T_{(t-98)//2},{d}' if final[-1] is None else f'R_{final[-1]},{(t-76)//2},{d}'


def generate(emit):
    saved,records=hidden_problem(3,8,62)
    sets=[frozenset(r[0]) for r in records]
    answer=[]
    for i,C in enumerate(sets):
        beta=(len(C)-1).bit_length()
        row=dict(id=i,name=name(records[i]),vertices=sorted(C),cardinality=len(C),lower_bits=beta)
        supersets=[j for j,D in enumerate(sets) if C<D and (len(D)-1).bit_length()==beta]
        if beta==6:
            row.update(six_status='impossible',reason='full_six')
        elif supersets:
            row.update(six_status='impossible',reason='implied',superset_id=supersets[0])
        else:
            constraints=[r[0] for j,r in enumerate(records) if i!=j]
            labels,stats,proof=search(len(saved),constraints)
            if labels is None:
                filename=f'certificates/negative_{i:03}.json'
                emit(filename,dump(dict(target=i,proof=proof)))
                row.update(six_status='impossible',reason='certificate',certificate=filename)
            else:
                values=[labels.get(v,0) for v in range(len(saved))]
                assert len(set(values))==45 and max(values)<64
                reads=[next(k for k in range(7) if len({values[v]%(1<<k) for v in D})==len(D)) for D in sets]
                assert [j for j,(D,q) in enumerate(zip(sets,reads)) if q>(len(D)-1).bit_length()]==[i]
                assert reads[i]==beta+1
                row.update(six_status='possible',reason='witness',labels=values,read_profile=reads,exception_read=reads[i])
            row['search_statistics']=stats
            print(i,row['name'],row['six_status'],flush=True)
        answer.append(row)
    data=dict(version='v3.11',dimension=3,cap=8,storage=[62,63],states=saved,cells=answer)
    emit('classification.json',dump(data))
    return data


def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
    writing=bool(sys.argv[1:]);names=set()
    def emit(name,data):
        names.add(name);path=ROOT/name
        if writing:path.parent.mkdir(exist_ok=True);path.write_bytes(data)
        else:assert path.read_bytes()==data,name
    data=generate(emit)
    assert {p.relative_to(ROOT).as_posix() for p in (ROOT/'certificates').glob('*.json')}==names-{'classification.json'}
    print(('WROTE' if writing else 'PASS'),len(names),'evidence files;',sum(r['six_status']=='possible' for r in data['cells']),'six-bit locations')

if __name__=='__main__':main()
