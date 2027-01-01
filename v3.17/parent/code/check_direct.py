from base import *
src=''.join(line(i).split(' ',1)[1] for i in (20,1000))
src+=' '.join(str(bits(cells[x])) for t in pairs for x in t)+'\n'
proc=subprocess.run([str(Path(sys.argv[1]).resolve())],input=src,capture_output=True,check=True,text=True)
counts=load('data/counts.json')
a,b={},{}
for row in proc.stdout.splitlines():
    kind,u,v=row.split()
    u,v=int(u),int(v)
    if kind=='repair':
        st=tuple((u>>(2*i))&3 for i in range(3))
        assert 0 not in st and u<64
        b[tuple(3-j for j in st)]=v
    else:
        assert kind=='exception'
        a[u%32,u//32]=v
assert [[p,t,n] for (p,t),n in sorted(a.items())]==counts['exception']
print('PASS exceptional prefixes by pair and triple counts')
assert all(b.get(tuple(k),0)==n for k,_,n in counts['repair_table'])
assert len(b)==24 and sum(b.values())==counts['repair_total']
print('PASS 24 realized repair patterns and 3 excluded patterns by direct projection')
print('PASS',sum(b.values()),'repair labels')
