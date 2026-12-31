"""For each endpoint pair and each possible length class, find ONE shortest
focal walk optimal for ALL ordered pairs of marked cuts simultaneously."""
from model import *
from collections import Counter
def cost_matrix(w,E):
    mat=[[abs(i-j) for j in range(len(P[w[0]]))] for i in range(len(P[w[0]]))]
    for x,y in zip(w,w[1:]):
        a,b,c=E[x,y]
        links=[(k,k if k<=a else k+c-b) for k in range(len(P[x])) if k<=a or k>=b]
        mat=[[min(row[u]+abs(v-j) for u,v in links) for j in range(len(P[y]))] for row in mat]
    return mat
def build(z):
    E=changes(P,z)
    assert sorted([i,j] for i,j in E if i<j)==load('focal.json')['digits'][z]['edges']
    graph=defaultdict(list)
    for (i,j) in sorted(E):
        for flag in (False,True):
            if flag or i in L:graph[i,flag].append((j,flag or j in S))
    rows=[]
    for p in range(10):
        start=(p,p in S);d=bfs(graph,start)
        assert set(d)==({(u,True)for u in L|S}|({(u,False)for u in L} if p in L else set()))
        def walks(node):
            if node==start:yield [p];return
            for u in d:
                if d[u]+1==d[node] and node in graph[u]:
                    for w in walks(u):yield w+[node[0]]
        for q,f in sorted(d):
            M=lower(p,q,f)
            w=next(w for w in walks((q,f)) if cost_matrix(w,E)==M)
            assert len(w)-1==d[q,f] and (not S.isdisjoint(w))==f
            rows.append(dict(z=z,p=p,q=q,visit=int(f),walk=w,cost=M))
    return rows
def main():
    rows=build(0)+build(1)
    n=Counter(x['visit'] for x in rows)
    cells=sum(len(t) for x in rows for t in x['cost'])
    print('PASS universal walks',len(rows),'long only',n[0],'short visit',n[1],'matrix entries',cells)
    assert len(rows)==298 and cells==2*(77**2+56**2)
    for z in [0,1]:
        same=[x for x in rows if x['z']==z and x['p']==x['q'] and x['visit']]
        trip=[len(x['walk'])-1 for x in same]
        print('digit',z,'round trips',trip)
        assert trip==[[6,4,2,2,0,0,0,6,4,4],[8,6,4,4,0,0,0,4,2,2]][z]
        M=same[0]['cost']
        for i,j in product(range(8),repeat=2):
            penalty=2*max(0,min(i,j,4-i,4-j))
            assert M[i][j]==abs(i-j)-int(min(i,j)==0 and max(i,j)>=4)+penalty
        print('P0 walk',same[0]['walk'])
        for x in same:
            p=x['p'];M=x['cost']
            assert M[0][-1]==max(map(max,M))==6
            if p in L:
                R=lower(p,p,False)
                assert all(R[i][j]==abs(i-j) and R[i][j]-M[i][j]<=1 for i,j in product(range(8),repeat=2))
        print('PASS diagonal class bounds, maximum saving and cut penalties')
    file=ROOT/'data/walks.json'
    b=('['+',\n'.join(json.dumps(x,separators=(',',':'))for x in rows)+']\n').encode()
    if '--build' in sys.argv:file.write_bytes(b)
    assert file.read_bytes()==b
    print('PASS certificates match',sha(b))
if __name__=='__main__':main()
