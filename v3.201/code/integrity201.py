"""Manifest, synchronized displays and worked numerical examples."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=33
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'

def inventory(files):
    assert len(files)==COUNT and MANIFEST in files, 'unexpected inventory'
    sums=''.join(sha256(files[n]).hexdigest()+'  '+n+'\n'
                 for n in sorted(files) if n!=MANIFEST)
    assert files[MANIFEST]==sums.encode('utf8'), 'manifest mismatch'

def equations(tex,ja):
    en=re.findall(EN,tex,re.S)
    jp=re.findall(JA,ja,re.S)
    assert [j for s,j in jp]==list(map(str,range(1,63))) and len(en)==62
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='74ae912dde6ad4dd2efdb2d8125bffd45560e7fc8936813b0b0790247c6d4d91', 'display digest'
    assert r"\[" not in tex and r"\[" not in ja
    return en

def examples(read):
    lines=read("results/simultaneous201.log").splitlines()
    rows={}
    for i in range(2,len(lines)-1,3):
        n,M,H,p,q,_,nr,dc,tc,dq,tq=map(int,lines[i].split())
        C,Q=([int(u) for u in line.split()[1:]] for line in lines[i+1:i+3])
        assert (sum(C),len(C)-1,sum(Q),len(Q)-1)==(dc,tc,dq,tq)
        assert nr==q+2 and tq==p*H-q-3 and C[-1]==Q[-1]==1
        rows[M,H,n]=(C,Q)
    assert len(rows)==20 and sum(n*H-M+2 for M,H,n in rows)==337
    C,Q=rows[9,7,3]
    assert (sum(C),len(C),C[29],sum(Q),len(Q))==(274,31,0,21,21)
    assert Q[:9]==[0]*9
    # Equation (62), evaluated by convolution, including all zero positions.
    rev=[0]*35
    for i in (0,2,4):
        for j in (0,1,2,3,4,6,7):
            rev[14+i+j]+=1
    assert rev[::-1]==Q+[0]*14
    assert (sum(rows[9,10,2][1]),len(rows[9,10,2][1])-1)==(978,46)
    direct=read("results/derivative201.log").splitlines()
    assert direct[-1]=="cases 9 weights 277"
    border=read("results/border201.log").splitlines()
    assert border[:-1]==["M H n p q 9 10 2 6 11","B dimensions 8008 3003","Cokernel weights total top 60 978 46"]
    values=list(map(int,border[-1].split()[1:]))
    assert values==rows[9,10,2][1]+[0]*13 and len(values)==60
    r=read("results/restrict201.log")
    assert 'degrees 1584' in r and 'profiles 69' in r
    assert r.split()[-1]==read("results/universal201.log").split()[-1]
    assert r.split()[-1]=='27f259c10cd1eb0fba04f240732e56089f0003e4e4dfb119ef6dbfa04d169363'
    overlap=0
    for line in direct[:-1]:
        head,values=line.split(" Q ")
        M,H,n,p,q=map(int,head.split()[5:10])
        vector=list(map(int,values.split(",")))
        assert len(vector)==p*H and sum(vector)==int(head.split()[-1])
        if (M,H,n) in rows:
            want=rows[M,H,n][1]
            assert vector==want+[0]*(len(vector)-len(want))
            overlap+=1
        else:
            assert (M,H,n)==(7,8,3) and not any(vector)
    assert overlap==8
    depths=read('results/depth201.log').splitlines()
    row,=[s for s in depths if s.startswith("19 3 5 20 ")]
    assert row=="19 3 5 20 0 0 1 1 2 2"
    return ','.join(map(str,Q[9:])),','.join(row.split()[4:])

def check_text(text,values,lang):
    s=''.join(text.split()).replace('$','').replace('\u2212','-')
    assert '(M,H,p,q)=(9,7,5,12)' in s and '(M,H,p,q)=(19,3,5,20)' in s
    seq,depth=values
    if lang=='en':
        assert 'dimensionsinweights9through20are'+seq+'.Thetotalis21.' in s
        assert 'sixdepthsinorderare'+depth+'.' in s
        assert 'dimension274andtopweight30' in s and 'componentat29vanishes' in s
        assert '978.Thehighestweightis46.' in s
    else:
        assert '\u91cd\u307f9\u304b\u308920\u307e\u3067\u306e\u6b21\u5143\u306f'+seq+'\u3067\u3042\u308b\u3002\u7dcf\u6b21\u5143\u306f21\u3067\u3042\u308b\u3002' in s
        assert '\u516d\u3064\u306e\u6df1\u3055\u306f\u9806\u306b'+depth+'\u3068\u306a\u308b\u3002' in s
        assert '\u7dcf\u6b21\u5143\u306f274\u3001\u6700\u9ad8\u91cd\u307f\u306f30' in s and '\u91cd\u307f29\u306e\u6210\u5206\u306f\u96f6' in s
        assert '978\u3092\u4e0e\u3048\u308b\u3002\u6700\u9ad8\u91cd\u307f\u306f46' in s
