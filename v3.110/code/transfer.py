"""Integer verification of the new rows added to (23).
Plane letters in a key are in the order pi, nu, rho.
"""
import limit
from heights import ROOT, ORDER, E, D, degree, system, pairs, closure
from collections import Counter
from pathlib import Path
import csv
import json
import sys

def prior():
    with (ROOT/'results/remaining.tsv').open('r',encoding='ascii',newline='') as f:
        for line in csv.DictReader(f,delimiter='\t'):
            assert line['result']=='retained'
            yield int(line['epsilon']),line['motion_'+ORDER],line['full']

def rows(ep,w,full):
    names, rules=system(ep,w,full)
    m=dict.fromkeys(E,0)|dict(zip(ORDER,map(int,w),strict=True))
    s={x:D[x]-m[x]-ep*(x=='F') for x in E}
    assert sum(s.values())==9-ep
    for pi,nu,C in pairs:
        # Rows with a nonpositive height difference follow from (17).
        if sum(s[x] for x in pi)+ep*('F' in pi)<degree(C):continue
        for rho in sorted({closure(C[:2]+x) for x in E if x not in pi}):
            # Use only distinct stationary roots outside pi and rho.
            if not m['F'] and 'F' not in pi+rho:continue
            outside=set(E)-set(pi+rho)
            k=sum(s[x] for x in outside)
            if not k:continue
            other=[x for x in rho if x not in C]
            n=9-degree(C)-sum(s[x] for x in other)
            factors={x:D[x]-s[x] for x in other if m[x]}
            if degree(rho)<9:factors['res']=9-degree(rho)
            assert sum(factors.values())==n
            for a,d in factors.items():
                b=n-d
                if b>=k:continue
                tag='transfer.'+'.'.join([pi,nu,rho,a])
                assert tag not in rules
                def height(u):
                    if a=='res':return int(u==rho)-int(len(u)==1 and u in rho)
                    return int(u==a)
                rules[tag]=[k*height(u)+(k-b)*((u==pi)-(u==nu)) for u in names]+[0]
    return names,rules

def main():
    if len(sys.argv) not in (1,3):
        raise SystemExit('Usage: python -B code/transfer.py [DECISIONS.tsv REMAINING.tsv]')
    data=json.loads((ROOT/'data/transfer.json').read_text('ascii'))
    assert len(data)==69
    lines=['epsilon\tmotion_'+ORDER+'\tfull\tdecision\tterms']
    tally=Counter()
    nrows=0
    for e,w,f in prior():
        names,ineq=rows(e,w,f)
        nrows+=sum(j.startswith('transfer.') for j in ineq)
        rec=data.pop(w)
        assert rec and all(type(a)==int and a>=0 for a in rec.values())
        if set(rec)==set(names):
            label='retained'
            for key,a in ineq.items():
                assert sum(x*rec[n] for n,x in zip(names,a[:-1],strict=True))>=a[-1],(w,key)
        else:
            label='excluded'
            assert set(rec)<=set(ineq) and min(rec.values())>0
            assert any(k.startswith('transfer.') for k in rec)
            tot=[sum(c*ineq[j][i] for j,c in rec.items()) for i in range(len(names)+1)]
            assert not any(tot[:-1]) and tot[-1]>0,w
        lines.append('\t'.join(map(str,[e,w,f,label,len(rec)])))
        tally[e,len(f),label]+=1
    assert not data and len(lines)==70 and nrows==155811
    print('New inequalities checked:',nrows)
    for e,r,a,b in [(0,3,0,9),(0,4,18,22),(1,3,0,12),(1,4,4,4)]:
        assert tally[e,r,'excluded']==a and tally[e,r,'retained']==b
        print('epsilon',e,'full',r,'excluded',a,'retained',b)
    print('Verified 22 contradictions and 47 feasible assignments in integer arithmetic.')
    survivors=[lines[0]]+[x for x in lines[1:] if x.split('\t')[3]=='retained']
    assert len(survivors)==48
    for i,(stem,table) in enumerate([('transfer',lines),('remaining47',survivors)],1):
        content=('\n'.join(table)+'\n').encode('ascii')
        if len(sys.argv)==3:
            Path(sys.argv[i]).write_bytes(content)
        else:
            assert content==(ROOT/'results'/(stem+'.tsv')).read_bytes()
if __name__=='__main__':main()
