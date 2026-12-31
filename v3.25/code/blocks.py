"""Permutation of contiguous position blocks. Check the length-filtered
cover graphs, then minimize local substitution costs plus crossing costs.
An optional JSON file specifies a block query, see README.md.
"""
from model import *
from collections import Counter

def audit():
    counts=Counter();nt=0
    for u in V:
        for v in sorted({u}|down[u]):
            paths_uv=paths(u,v)
            H={len(w)-1 for w in paths_uv}
            counts[len(H)]+=1
            for h in H:
                E=defaultdict(set)
                for w in paths_uv:
                    if len(w)-1<h:continue
                    for a,b in zip(w,w[1:]):
                        E[a].add(b);E[b].add(a)
                # A distance potential is a lower-bound certificate.
                f=bfs(E,u)
                assert f[v]==h and all(abs(f[i]-f[j])<=1 for i in E for j in E[i])
                nt+=1
    assert len(V)==593 and counts=={1:5640,2:84,3:5} and nt==5823
    print('PASS length filters, vertices',len(V),'intervals',sum(counts.values()),'checks',nt,'histogram',dict(sorted(counts.items())))

def local_costs(T,edits,p):
    # Record the running minimum of the local path length, including endpoints.
    n=[len(w)-1 for w in T]
    adj=defaultdict(list)
    for i,j in edits:adj[i].append(j)
    initial=(p,n[p])
    todo=[initial];d={initial:0};out=[{} for w in T]
    for i,h in todo:
        out[i][h]=d[i,h]
        for j in adj[i]:
            x=(j,min(h,n[j]))
            if x not in d:
                d[x]=d[i,h]+1;todo.append(x)
    assert all(out)
    return out

def optimum(cost,order):
    assert sorted(order)==list(range(len(cost)))
    inv=[(i,j) for i,j in combinations(range(len(cost)),2) if order.index(i)>order.index(j)]
    def value(h):
        return sum(c[k] for c,k in zip(cost,h))+sum(h[i]*h[j] for i,j in inv)
    return min((value(h),h) for h in product(*cost))

def solve_blocks(obj):
    digits={int(i):v for i,v in obj.get('digits',{}).items()}
    assert all(i in options and isinstance(v,int) and 0<=v<len(options[i]) for i,v in digits.items())
    costs=[]
    for u,v,p,q in obj['blocks']:
        assert u in V and v in down[u]|{u}
        T=paths(u,v)
        assert 0<=p<len(T) and 0<=q<len(T)
        costs.append(local_costs(T,changes(T,digits),p)[q])
    distance,h=optimum(costs,obj['order'])
    return {'distance':distance,'one_optimal_length_vector':h,'local_costs':costs}

if __name__=='__main__':
    if len(sys.argv)>1:
        print(json.dumps(solve_blocks(json.loads(Path(sys.argv[1]).read_text())),indent=2))
    else:
        audit()
        obj=load('blocks.json')
        res=solve_blocks(obj)
        assert res['distance']==23 and res['local_costs']==[{7:0,6:8},{4:0,3:2}]
        print('PASS reversing two nongraded blocks',res)
