"""Verify terminal inequalities and the two coherent necessity walks."""
from graphs import *
import struct,zlib,sys


def read_certificate(path=None):
    b=zlib.decompress((ROOT/'data/closure.zlib').read_bytes()) if path is None else Path(path).read_bytes()
    assert b[:8]==b'F3.30C01'
    offset=8
    def u16():
        nonlocal offset
        x=struct.unpack_from('<H',b,offset)[0];offset+=2
        return x
    assert u16()==20
    out=[]
    for v,p,q in UNIVERSAL:
        T=paths(571,v);H=len(T[p])-1
        assert [u16() for _ in range(5)]==[v,p,q,len(T),H]
        F=[]
        for x,t in enumerate(T):
            L=[]
            for k in range(u16()):
                cost=b[offset];offset+=1
                M=[]
                for i in range(H+1):
                    M.append(tuple(b[offset:offset+len(t)]));offset+=len(t)
                L.append((cost,tuple(M)))
            F.append(L)
        out.append(F)
    assert offset==len(b)
    return out


def parse_walks(path):
    numbers=list(map(int,Path(path).read_text().split()));pos=0;out=[]
    def take(n):
        nonlocal pos
        a=numbers[pos:pos+n];pos+=n;assert len(a)==n;return a
    for v,p,q in UNIVERSAL:
        H=case(v,p,q)['H']
        assert take(5)==[v,p,q,H,8]
        W=[]
        for k in range(8):
            cost,coherent,length=take(3);walk=take(length)
            M=[take(H+1) for _ in range(H+1)]
            W.append(dict(cost=cost,coherent=bool(coherent),walk=walk,matrix=M))
        out.append(dict(v=v,p=p,q=q,walks=W))
    assert pos==len(numbers)
    return out


def check():
    F=read_certificate();W=load('data/terminal_walks.json')
    assert len(F)==len(W)==20
    details=[];coefficient_checks=0;route_edges=0
    constants={0:1,3:2,4:2,6:3,7:4}
    for triple,f,witness in zip(UNIVERSAL,F,W,strict=True):
        v,p,q=triple;c=case(v,p,q);H=c['H'];t=c['t'];C=c['matrix']
        E=c['support'];J=c['J'];end=max(J)
        L=f[q]
        assert len(L)==8 and [x[0]-t for x in L]==[-2,-2,-1,-1,-1,0,0,1]
        assert (witness['v'],witness['p'],witness['q'])==triple
        for k,record in enumerate(witness['walks']):
            walk=record['walk'];M=matrix(v,p,walk)
            assert walk[-1]==q and len(walk)-1==record['cost']==L[k][0]
            assert M==L[k][1]==tuple(map(tuple,record['matrix']))
            digits={};coherent=True
            for x,y in zip(walk,walk[1:]):
                row,digit=graph(v)[x,y][3:]
                if row>=0:
                    if row in digits and digits[row]!=digit:coherent=False
                    digits[row]=digit
                if k in (1,2):assert row<0 or PROBE.get(row,0)==digit
                route_edges+=1
            assert coherent==record['coherent']
        for i,j in E:
            A=int(i<=2 and j>=3);B=int(i>=4 and j<=2)
            ac=int(i in (1,2) and j==4);bc=int(i in J and j==1)
            tail=int(i>end and j==0);outer=int(i==0 and j>=5)
            assert L[1][1][i][j]-C[i][j]==2*bc-A-tail
            assert L[2][1][i][j]-C[i][j]==2*ac-B-outer
            assert L[5][1][i][j]==C[i][j]
            for k,const in constants.items():
                assert L[k][0]-t==L[1][0]+L[2][0]-2*t+const
                residual=L[k][1][i][j]+C[i][j]-L[1][1][i][j]-L[2][1][i][j]
                assert residual>=0
            coefficient_checks+=8
        details.append(dict(v=v,p=p,q=q,H=H,J=J,t=t,support=len(E)))
    result=dict(cases=details,terminal_labels=160,coefficient_checks=coefficient_checks,
                route_edges=route_edges,coherent_necessity_walks=40,
                probe=PROBE,independent_scientific_verification=False)
    print('PASS 20 support sets, 160 terminal matrices,',coefficient_checks,'coefficient checks')
    print('PASS 40 necessity walks in one fixed system,',route_edges,'terminal walk edges')
    return result


if __name__=='__main__':
    result=check()
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
