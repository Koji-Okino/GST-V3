"""Verify all high-gap candidates, the two endpoints and the one-mark bounds."""
import csv
from routes import *
from export import universal,cases
from cuts import two,single,start,push
from floors import floors
from model import ends

def matrix(H,E,w):
    M=start(H)
    for x,y in zip(w,w[1:]):
        M=push(M,E[x,y][:3])
    return M

def boundary():
    T=paths(571,497)
    E=edits(T,book({626:1,756:2}))
    for w,expected in [
       ([2,14,20,55,58,64,129,130,132,137,135,139],(11,5,3)),
       ([2,5,6,0,10,68,69,73,138,139],(9,2,6))]:
        M=matrix(6,E,w)
        assert min(len(T[x])-1 for x in w)==5
        assert (len(w)-1,M[1][4],M[5][1])==expected
    assert len(T[2])==len(T[139])==7

def check(rows,out):
    grouped=defaultdict(list)
    for v,p,q,h,rho in rows:
        grouped[v].append((p,q,h,rho))
    assert sorted(grouped)==sorted(ends+(530,))
    assert [len(grouped[v]) for v in sorted(grouped)]==[1086,749,464,231,17]
    table=[]; single_total=states=worst=boundchecks=0
    cases_by_v={}
    for v,L in sorted(grouped.items()):
        T=paths(571,v)
        H=max(map(len,T))-1
        R=floors(T)[H-1]
        E=graph(571,v)
        G=[[] for _ in T];C=[[] for _ in T]
        for (x,y),(l,r,t,k,d,penalty) in E.items():
            G[x].append((y,l,r,t,1+penalty))
            if k<0:C[x].append(y)
            if len(T[x])==len(T[y])==H+1:assert k<0
        paths_by_p={p:shortest_paths(C,T,p) for p in sorted(set(x[0] for x in L))}
        targets=defaultdict(list)
        for p,q,h,rho in L:
            assert p<q and h==H-1 and len(T[p])==len(T[q])==H+1
            assert T[p][1]==557 and T[q][1]==570
            w=paths_by_p[p][q]
            M=matrix(H,E,w)
            n=len(w)-1
            def cost(i,j):return R[T[p][i]][T[q][j]]
            i=next(k for k in range(H+1) if k-1>cost(k,1))
            j=next(k for k in range(H+1) if k-1>cost(1,k))
            assert (cost(1,j),cost(i,1))==(j-2,i-2)
            assert (M[1][j],M[i][1])==(j-1,i-1)
            assert max(M[r][s]-cost(r,s) for r in range(H+1) for s in range(H+1))==1
            assert 40<=41+n-rho<=43
            table.append([v,p,q,h,rho,n,i,j,' '.join(map(str,w))])
            targets[q,j].append((p,i,n,rho))
        initial=states
        local_worst=0
        for (q,j),items in sorted(targets.items()):
            # Reversal preserves cost: start at the final cuts (j,1).
            for a in (14,26):
                D=two(T,G,q,j,a,41-a)
                states+=len(D)
                for p,i,n,rho in items:
                    assert D[p,1,i]==n+(j-1)*a+(i-1)*(41-a)
                    boundchecks+=1
            for y in range(H+1):
                D=single(T,G,q,y)
                for p,i,n,rho in items:
                    for x in range(H+1):
                        z=D[p,x]-rho-41*R[T[p][x]][T[q][y]]
                        local_worst=max(local_worst,z)
                        single_total+=1
        worst=max(worst,local_worst)
        cases_by_v[v]=dict(pairs=len(L),targets=len(targets),states=states-initial,
                           largest_single=local_worst)
    assert len(table)==len(set(tuple(r[:3]) for r in table))==2547
    assert boundchecks==5094 and single_total==210896 and worst==8
    print('PASS',len(table),'common walks,',boundchecks,'endpoint bounds,',states,'two-cut states')
    print('PASS',single_total,'one-mark bounds, largest',worst)
    with (out/'candidates.csv').open('w',newline='') as f:
        c=csv.writer(f,lineterminator='\n')
        c.writerow(['v','p','q','h','rho','t','i','j','walk'])
        c.writerows(table)
    boundary()
    ex={}
    selected={(v,p,q):(h,n,i,j,list(map(int,w.split()))) for v,p,q,h,_,n,i,j,w in table}
    count=steps=0
    for name,obj,(v,p,q,i,a) in cases():
        h,n,r,j,w=selected[v,p,q]
        assert (i,4)==(r,j)
        K,m=analyze(obj)
        assert K==a*(41-a) and m=={(1,j):a,(i,1):41-a}
        moves=lift(obj,w)
        d=K+n+3*a+(i-1)*(41-a)
        assert len(moves)==d
        count+=1;steps+=d
        ex[name]=[K,d]
        if (v,p,q,a)==(497,2,139,20):
            assert (K,d,n)==(420,575,11)
            (out/'universal.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')
            (out/'moves.json').write_text(json.dumps(moves,separators=(',',':'))+'\n')
    assert count==260
    print('PASS two outside walks and',count,'full examples,',steps,'moves')
    info=dict(cap=cap,bg=bg,partitions=split,groups=cases_by_v,examples=ex,total_moves=steps)
    (out/'cuts.json').write_text(json.dumps(info,sort_keys=True,indent=1)+'\n')

if __name__=='__main__':
    check([list(map(int,s.split())) for s in Path(sys.argv[1]).read_text().splitlines()],Path(sys.argv[2]))
