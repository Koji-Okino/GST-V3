"""Screen terminal triples, with two forms of the new exclusions."""
from pathlib import Path
from runpy import run_path
from hashlib import sha256
from collections import Counter
root=Path(__file__).resolve().parents[1]
run_path(str(root/'code/limit.py'))
def table(name):
    return [tuple(map(int,t.split())) for t in (root/'data'/name).read_text('ascii').splitlines()[1:]]
def count(name,rows):
    print(name,len(rows),len({t[3:5] for t in rows}))
def remove(F,name):
    global T
    T=[t for t in T if not F(*t)]
    count(name,T)
S=[t for t in table('terminal192.tsv') if t[2]>30]
assert len(S)==88573
T=S
count('Initial',T)
remove(lambda e,m,q,i,j,r,k:m>=5+i*(j+1)*(j+2)+2*j,'Blocks')
remove(lambda e,m,q,i,j,r,k:m>=5+j*(i+1)*(i+2)+2*i and e>=max(5,j)+2*i*j+2,'Reversed')
remove(lambda e,m,*_:e>=35,'Both groups')
remove(lambda e,m,q,i,j,*_:m>=35 and e>=15 and j>=7,'Second group')
def alternative(e,m,q,i,j,r,k):
    for a,b in [(i,j),(j,i)]:
        if a!=i and e-max(j,5)<2*(1+i*j):continue
        if m-5>=(b+2)*k-b*(b+1)-2:return False
    if e>=35:
        masses={u*e+v*m for u in range(i+1) for v in range(j+1) if u or v}
        assert len(masses|{e*m-u for u in masses})>=14
        return False
    return m<35 or len(set(range(1,j+1))|set(range(e-j,e)))<14
assert [t for t in S if alternative(*t)]==T and len(T)==37899
A=[t for t in T if t[5]<=97]
B=[t for t in T if t[2]<=40]
assert [t[:3] for t in B]==[t[:3] for t in table('projection193.tsv')]
print('Complement, projection, intersection',len(A),len(B),len(set(A)&set(B)))
assert (len(A),len(B),len(set(A)&set(B)))==(554,239,24)
remove(lambda e,m,q,i,j,r,k:r<=97 or q<=40,'Remaining')
assert T==table('remaining193.tsv') and len(T)==37130
print('Minima',*map(min,zip(*T)))
print('Maxima',*map(max,zip(*T)))
print('SHA256',sha256((root/'data/remaining193.tsv').read_bytes()).hexdigest())

assert T==sorted(set(T)) and len(set(x[3:5] for x in T))==341
assert tuple(map(min,zip(*T)))==(7,14,41,1,1,98,9)
assert tuple(map(max,zip(*T)))==(34,162,3563,26,24,941,240)
assert [x[3:5] for x in T if x[-1]==9]==[(2,2)]*22
print("Smallest remaining k = 9: 22 triples, all i = j = 2.")
