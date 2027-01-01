from groups import *
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
from time import monotonic
def box(G,q):
 return {k:[i for i,t in enumerate(opts) if all(v&q for v in t)] for k,opts in G.items()}
def satgen(G,sol='cadical195'):
 t=monotonic()
 vs=sorted({v for o in G.values() for e in o for v in e})
 lit={v:i+141 for i,v in enumerate(vs)}
 db=[[-lit[v]]+[i+1 for i in show(v)] for v in vs]
 nv=max(lit.values())
 flags={}
 for k,o in G.items():
    flags[k]=[]
    for e in o:
        nv+=1;flags[k].append(nv)
        for v in e:db.append([-nv,lit[v]])
    db.append(flags[k][:])
 db+=[[-1-i for i in sorted(a-I)] for a in F]
 db+=[[-1-i]for i in I]
 card=CardEnc.atmost([i+1 for i in sorted(ALL-I)],bound=17,top_id=nv,encoding=EncType.seqcounter)
 db+=card.clauses
 questions=[];cen=[]
 print('start',len(db),card.nv,flush=True)
 with Solver(name=sol,bootstrap_with=db) as s:
    while s.solve():
        a=set(s.get_model())
        q=bits(i for i in ALL-I if i+1 in a)
        assert q.bit_count()<=17 and q|bits(I) not in A
        cut=box(G,q)
        assert all(cut.values())
        clause=[flags[k][i]for k,o in G.items() for i in range(len(o)) if i not in cut[k]]
        s.add_clause(clause)
        fraction=prod(map(len,cut.values()))/prod(map(len,G.values()))
        questions.append(show(q));cen.append(cut)
        if len(questions)<10 or len(questions)%100==0:
            print(len(questions),round(fraction,6),len(clause),s.accum_stats(),round(monotonic()-t,3),flush=True)
        if len(questions)%100==0:(D/'q.json').write_text(json.dumps(questions))
        if not clause:break
 print('END',len(questions),s.accum_stats(),round(monotonic()-t,3))
 (D/'q.json').write_text(json.dumps(questions))
if __name__=='__main__':satgen(mk())
