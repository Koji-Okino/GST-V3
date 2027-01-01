from basics import *
Z=U-BASE
def neigh(k):return Z-{d for a in F if k in a for d in a}
def Nset(s):return set.intersection(Z,*(neigh(c) for c in s))
rect={frozenset(Z)}
for c in sorted(Z):rect|={r&neigh(c) for r in rect}
if __name__=='__main__':
 for k in [61,62]:
    opts=[set(x) for x,y,v in json.load(open('project%d.json'%k))]
    for s in sorted(rect,key=lambda a:(len(a),sorted(a))):
        t=Nset(s)
        if (len(s),sorted(s))>(len(t),sorted(t)):continue
        print(k,sorted(s),sorted(t),[v for v in opts if v<=s],[v for v in opts if v<=t])
