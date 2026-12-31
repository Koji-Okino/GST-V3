"""Create the 260 fixed examples supported on universal pairs."""
from routes import *
from model import ends

def universal(v):
    if v not in ends:return []
    T=paths(571,v)
    P=[p for p,x in enumerate(T) if x[:5]==(571,557,521,519,500)
       and set(x)&{499,491,481,445}]
    Q=[q for q,x in enumerate(T) if x[:6]==(571,570,567,564,550,530)]
    assert len(Q)==1 and all(p<Q[0] for p in P)
    return [(p,Q[0]) for p in P]

def cases():
    for v in sorted(ends):
        T=paths(571,v)
        for p,q in universal(v):
            i=next(k for k,z in enumerate(T[p]) if z in (499,491,481,445))
            for a in range(14,27):
                name=f'u{v}_{p:03}_{q:03}_{a}.json'
                obj=placement(v,p,q,{},marks_for(i,4,a))
                yield name,obj,(v,p,q,i,a)

if __name__=='__main__':
    assert len(sys.argv)==2
    d=Path(sys.argv[1]);d.mkdir()
    for name,obj,_ in cases():
        (d/name).write_text(json.dumps(obj,separators=(',',':'))+'\n')
    assert len(list(d.iterdir()))==260
    print('Exported 260 examples')
