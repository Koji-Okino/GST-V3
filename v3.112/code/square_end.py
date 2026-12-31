"""Last four assignments for a persistent double root. Python 3, integers only."""
from itertools import combinations, product
from square import DATA, DictReader, V, json, system, var

def extra(orient):
    # Increasing order of marks q,a,0,1,b. The distance between 0 and 1 is one.
    gt = [var('r',4)-var('s',4)]
    gt.append(var('u',4)-var(2))
    weak = []
    for eps,h,I in zip(orient,('d','X','P','S1'),('01234','0134','0134','0123')):
        for i,j in combinations(map(int,I),2):
            weak.append(eps*(var(h,j)-var(h,i)))
    return gt,weak

def verify(rows,cert):
    assert len(cert)==len(rows)==3 and cert[1]
    v = V()
    for p,(group,L) in enumerate(zip(cert,rows)):
        assert len(group)==len(set(i for i,t in group))
        for i,t in group:
            assert type(i) is int and 0<=i<len(L)
            assert type(t) is int and t and (p==0 or t>0)
            v = v + t*L[i]
    assert not v

def base():
    with (DATA/'f_assignments.tsv').open('r',encoding='ascii',newline='') as f:
        rows = list(DictReader(f,delimiter='\t'))
    cases = [r for r in rows if (r['order'],r['T'],r['delta'],r['index_A'],r['index_B'])==
                              ('qAGKB','+++++','-1','0','4')]
    assert [r['row'] for r in cases]==['2','31']
    eq,gt = system(cases[0])
    assert (eq,gt)==system(cases[1])
    return eq,gt

def main():
    eq,gt = base()
    certs = json.loads((DATA/'square_end.json').read_text('ascii'))
    assert len(certs)==16
    for orient,cert in zip(product((-1,1),repeat=4),certs):
        new,weak = extra(orient)
        verify((eq,gt+new,weak),cert)
    print('Last double-root case, all 16 monotonicity choices excluded')

if __name__=='__main__':
    main()
