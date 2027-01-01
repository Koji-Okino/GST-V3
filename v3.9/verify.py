"""Check supplied labels by integer horizons; verify the finite trace separately."""
import json
import resource
from pathlib import Path
from itertools import combinations_with_replacement
from collections import defaultdict,Counter
from v37_certificate import verify_instance
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
ROOT=Path(__file__).resolve().parent

def cells_at(cap,storage):
    saved=[(a,b) for a in range(cap+1) for b in range(a,cap+1)]
    index={v:i for i,v in enumerate(saved)};cells=set()
    for d in range(min(cap,(storage-54)//2)+1):
        for t in range(storage,100+2*cap):
            groups=defaultdict(set)
            for a,b in saved:
                if a<d:continue
                signature=(None if 76+2*a<=t else a,None if 98+2*b<=t else b)
                groups[signature].add(index[a,b])
            cells.update(frozenset(v) for v in groups.values() if len(v)>1)
    return saved,cells

def check_code(record):
    saved,cells=cells_at(record['cap'],record['storage']);labels=record['labels']
    assert record['states']==len(saved)==len(labels)
    assert record['cells']==len(cells)
    assert record['length']==(len(saved)-1).bit_length()
    assert len(set(labels))==len(labels) and all(0<=v<1<<record['length'] for v in labels)
    for cell in cells:
        b=(len(cell)-1).bit_length()
        assert len({labels[v]%(1<<b) for v in cell})==len(cell)
    return len(cells)

def check_short(witness):
    assert witness['storage']==62 and witness['cap']==8 and witness['states']==45
    saved,cells=cells_at(8,62);short=[c for c in cells if len(c)<=32]
    low=witness['low_labels'];full=witness['labels']
    assert len(low)==len(full)==45 and witness['short_cells']==len(short)==137
    assert witness['low_bits']==5 and witness['record_bits']==7
    assert all(0<=v<32 for v in low) and all(0<=v<128 for v in full)
    assert len(set(full))==45 and [v%32 for v in full]==low
    assert dict(Counter(Counter(low).values()))=={1:21,2:9,3:2}
    assert witness['multiplicities']=={'1':21,'2':9,'3':2}
    for cell in short:
        b=(len(cell)-1).bit_length()
        assert len({low[v]%(1<<b) for v in cell})==len(cell)
    large=[c for c in cells if len(c)>32]
    assert sorted(map(len,large))==[36,36,45]
    assert len({v%64 for v in full})<45
    return dict(short_cells=137,large_cell_sizes=[36,36,45],
                occupied_prefixes=len(set(low)),max_multiplicity=max(Counter(low).values()))

def verify_all():
    catalog=json.loads((ROOT/'catalog.json').read_text())
    assert [r['cap'] for r in catalog]==list(range(8)) and all(r['storage']==62 for r in catalog)
    onset=json.loads((ROOT/'onset60.json').read_text())
    assert onset['cap']==8 and onset['storage']==60
    cells=sum(check_code(r) for r in catalog)
    onset_cells=check_code(onset)
    cert=json.loads((ROOT/'obstruction62.json').read_text())
    assert (cert['storage'],cert['dimension'],cert['cap'])==(62,3,8)
    _,integer_cells=cells_at(8,62)
    assert {frozenset(r['vertices']) for r in cert['cells']}==integer_cells
    return dict(codebooks=len(catalog),codebook_cells=cells,onset_cells=onset_cells,
      certificate=verify_instance(cert),short=check_short(json.loads((ROOT/'short_reads.json').read_text())))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    print('PASS',verify_all())
