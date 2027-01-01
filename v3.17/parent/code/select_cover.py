"""Recover a labelled reduced minimum cover or a maximum-retention repair."""
import argparse
from aggregate import *
from low import solve
from family import violations

def pick(exe,digits):
    inp=''.join(line(j)+str(a)+'\n' for j,a in digits)
    binary=str(Path(exe).resolve())
    proc=subprocess.run([binary,'--select'],input=inp,text=True,capture_output=True,check=True)
    rows=[list(map(int,t.split())) for t in proc.stdout.splitlines()]
    assert [i for i,*_ in rows]==[j for j,_ in digits]
    return {i:v for i,*v in rows}

def profile(pos):
    selected=list(fixed);prefix=1;live=old.ALLMASK
    for i,k in enumerate(order):
        for t,m in zip(old.G[k],old.FAIL[k]):
            nxt=prefix*weight(t)
            length=nxt*sum(state(i+1,live&m)[0].values())
            if pos>=length:
                pos-=length
                continue
            selected.extend(t);prefix=nxt;live&=m
            break
        else:raise AssertionError('No group option')
    assert not live and 0<=pos<weight(selected) and len(selected)==65
    return sorted(selected),pos

def cover(exe,L,index):
    if L<6 or index<0 or index>=total(L):raise ValueError('Index or width outside the requested class')
    q=1<<(L-6)
    base,extra=divmod(index,factor(L))
    records,local=profile(base)
    number=old.rank(records+[20])
    digits=[]
    for j in records:
        local,v=divmod(local,w[j])
        digits.append((j,v))
    assert not local
    rows=pick(exe,digits)
    for j in records:
        for k in range(45):
            extra,v=divmod(extra,q)
            rows[j][k]+=64*v
    if L>6:rows[20]=solve(20,(q,extra))
    else:assert extra==0
    for j,lab in rows.items():
        assert set(violations(lab,cells,L))==V[j]
    return dict(width=L,index=index,class_size=total(L),v315_profile=number,
                total_violations=cost(rows),records=[dict(id=j,labels=rows[j]) for j in sorted(rows)])

def repair(exe,L,index):
    if L<6:raise ValueError('Use at least six bits')
    q=1<<(L-6)
    n=C['repair_total']*q**45
    if not 0<=index<n:raise ValueError('Repair index outside the requested class')
    high,rank=divmod(index,C['repair_total'])
    lab=pick(exe,[(1000,rank)])[1000]
    for k in range(45):
        high,v=divmod(high,q);lab[k]+=64*v
    bad=violations(lab,cells,L)
    assert Q.isdisjoint(bad)
    options=[j for j in E['best_new_records'] if V[j]<=set(bad)]
    assert len(options) in (1,2,4,8)
    keep=[i for i in E['old_ids_retained'] if L>6 or i!=20]
    return dict(width=L,index=index,class_size=n,retained_v313_ids=keep,
                added_labels=lab,added_violations=bad,reduced_choices=options)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('executable')
    ap.add_argument('width',type=int)
    ap.add_argument('index',help='A zero-based integer, or last')
    ap.add_argument('--repair',action='store_true')
    args=ap.parse_args()
    try:
        L=args.width
        if L<6:raise ValueError('Use a width of at least six')
        n=C['repair_total']*(1<<(45*(L-6))) if args.repair else total(L)
        j=n-1 if args.index=='last' else int(args.index)
        print(json.dumps((repair if args.repair else cover)(args.executable,L,j)))
    except ValueError as exc:ap.error(str(exc))
