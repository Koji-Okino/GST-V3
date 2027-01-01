"""Check the complete classification without search, encoder or cells.py."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import csv,hashlib,json,sys
from collections import Counter,defaultdict
from pathlib import Path
from v37_certificate import verify,verify_instance
ROOT=Path(__file__).resolve().parent


def reconstruct():
    states=[(None,a,b) for a in range(9) for b in range(a,9)]
    ids={s:i for i,s in enumerate(states)};sets={};witnesses={}
    for s in (62,63):
        occurrences=[]
        for t in range(s,116):
            for d in range(5):
                groups=defaultdict(set)
                for v,(_,a,b) in enumerate(states):
                    if a>=d:groups[None,None if t>=76+2*a else a,None if t>=98+2*b else b].add(v)
                for final,C in groups.items():
                    if len(C)>1:occurrences.append((t,d,final,frozenset(C)))
        witnesses[s]=occurrences
    for b in range(9):
        for c in range(b+1):
            for d in range(min(c,4)+1):
                C=frozenset(ids[None,a,b] for a in range(d,c+1))
                if len(C)>1:sets[C]=f'R_{b},{c},{d}'
    for c in range(9):
        for d in range(min(c,4)+1):
            C=frozenset(ids[None,a,b] for b in range(d,c+1) for a in range(d,b+1))
            if len(C)>1:sets[C]=f'T_{c},{d}'
    cells=sorted(sets,key=lambda C:(len(C),tuple(sorted(C))))
    assert len(cells)==140 and len(states)==45
    for s in (62,63):assert {x[3] for x in witnesses[s]}==set(cells)
    return states,cells,[sets[C] for C in cells],witnesses


def check_witness(values,cells,target,length):
    assert len(values)==len(set(values))==45
    assert all(type(v) is int and 0<=v<1<<length for v in values)
    profile=[next(k for k in range(length+1) if len({values[v]%(1<<k) for v in C})==len(C)) for C in cells]
    bad=[i for i,(C,q) in enumerate(zip(cells,profile)) if q>(len(C)-1).bit_length()]
    assert bad==[target]
    assert profile[target]==(len(cells[target])-1).bit_length()+1
    return profile


def verify_all(document=None):
    if document is None:document=json.loads((ROOT/'classification.json').read_text())
    states,cells,names,witnesses=reconstruct();rows=document['cells']
    assert document['version']=='v3.11'
    assert (document['dimension'],document['cap'],document['storage'])==(3,8,[62,63])
    assert document['states']==[list(s) for s in states]
    assert len(rows)==140 and [r['id'] for r in rows]==list(range(140))
    inherited=verify_instance(json.loads((ROOT/'obstruction62.json').read_text()))
    counts=Counter();proof_totals=Counter();possible=[];expected_files=set()
    for i,(row,C) in enumerate(zip(rows,cells)):
        beta=(len(C)-1).bit_length()
        assert row['vertices']==sorted(C) and row['name']==names[i]
        assert row['cardinality']==len(C) and row['lower_bits']==beta
        reason=row['reason'];counts[reason]+=1
        if reason=='witness':
            assert row['six_status']=='possible'
            profile=check_witness(row['labels'],cells,i,6)
            assert profile==row['read_profile'] and row['exception_read']==beta+1
            for entries in witnesses.values():
                for _,_,_,D in entries:
                    q=(len(D)-1).bit_length()+int(C==D)
                    assert len({row['labels'][v]%(1<<q) for v in D})==len(D)
                    counts['integer_horizon_witness_checks']+=1
            possible.append(row['name'])
        elif reason=='full_six':
            assert row['six_status']=='impossible' and beta==6
        elif reason=='implied':
            j=row['superset_id'];assert row['six_status']=='impossible'
            assert 0<=j<140 and C<cells[j] and (len(cells[j])-1).bit_length()==beta
        elif reason=='certificate':
            assert row['six_status']=='impossible'
            filename=f'certificates/negative_{i:03}.json';assert row['certificate']==filename
            expected_files.add(filename);proof=json.loads((ROOT/filename).read_text())
            assert proof['target']==i
            details=verify(45,[sorted(D) for j,D in enumerate(cells) if i!=j],proof['proof'])
            proof_totals.update(details)
        else:raise AssertionError('Unknown justification')
    assert expected_files=={p.relative_to(ROOT).as_posix() for p in (ROOT/'certificates').glob('*.json')}
    assert (counts['witness'],counts['certificate'],counts['implied'],counts['full_six'])==(20,56,61,3)
    seven=json.loads((ROOT/'one_cell.json').read_text())
    assert seven['saved']==[list(s) for s in states]
    check_witness(seven['seven']['labels'],cells,cells.index(frozenset(range(45))),7)
    source_rows=list(csv.DictReader((ROOT/'SOURCES.csv').open()))
    assert len(source_rows)==14
    for row in source_rows:assert hashlib.sha256((ROOT/row['member']).read_bytes()).hexdigest()==row['member_sha256']
    return dict(cells=140,states=45,classification_counts=dict(counts),possible_six=possible,
                possible_arbitrary_length=possible+['X'],negative_certificate_totals=dict(proof_totals),
                inherited_obstruction=inherited,source_hashes_checked=14,
                per_table_integer_horizon_occurrences=sum(map(len,witnesses.values())))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
    result=verify_all();data=(json.dumps(result,sort_keys=True,indent=2)+'\n').encode()
    if sys.argv[1:]:(ROOT/'verification.json').write_bytes(data)
    else:assert (ROOT/'verification.json').read_bytes()==data
    print(('WROTE' if sys.argv[1:] else 'PASS'),json.dumps(result,sort_keys=True))
