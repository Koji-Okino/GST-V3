"""Rank and select terminal profile histories, at a specified length."""
from history_model import *
import argparse

def coefficient(p,k): return p[k] if 0<=k<len(p) else 0
def choose_subset(n,k,index):
    if not 0<=index<comb(n,k): raise ValueError('Shuffle index outside range')
    out=[];start=0
    for left in range(k,0,-1):
        for x in range(start,n-left+1):
            block=comb(n-x-1,left-1)
            if index<block:out.append(x);start=x+1;break
            index-=block
    return out
def subset_rank(n,chosen):
    value=0;start=0;k=len(chosen)
    for i,x in enumerate(chosen):
        value+=sum(comb(n-y-1,k-i-1) for y in range(start,x));start=x+1
    return value

class Histories:
    def __init__(self,source='all',saturated=False):
        if source not in ('all','I','II','III'):raise ValueError('Unknown source')
        self.source=source;self.saturated=saturated
        self.p=S if saturated else P;self.edges=EDGE if saturated else LOW
        self.rows=DISJOINT if source=='all' else [[(v,) for v in TOPS[source]]]
        self.suffix=[];self.factors=[]
        for row in self.rows:
            factors=[polyadd(self.p[v] for v in roots) for roots in row]
            suffix=[[1] for _ in range(len(row)+1)]
            for i in range(len(row)-1,-1,-1):suffix[i]=shuffle(factors[i],suffix[i+1])
            self.factors.append(factors);self.suffix.append(suffix)
    def size(self,length):
        if type(length)!=int or length<0:raise ValueError('Length must be a nonnegative integer')
        return sum(coefficient(a[0],length) for a in self.suffix)
    def local_select(self,roots,k,index):
        for v in roots:
            n=coefficient(self.p[v],k)
            if index>=n:index-=n;continue
            if k==0:return [v]
            return [v]+self.local_select(tuple(sorted(self.edges[v])),k-1,index)
        raise ValueError('Local history index outside range')
    def local_rank(self,roots,path):
        v=path[0];k=len(path)-1
        if v not in roots or not coefficient(self.p[v],k):raise ValueError('Invalid local history')
        rank=sum(coefficient(self.p[u],k) for u in roots if u<v)
        if k:return rank+self.local_rank(tuple(sorted(self.edges[v])),path[1:])
        if self.edges[v]:raise ValueError('History must terminate at a minimal record')
        return rank
    def select(self,length,index):
        total=self.size(length)
        if type(index)!=int or not 0<=index<total:raise ValueError('Index outside range')
        original=index;part=0
        while index>=coefficient(self.suffix[part][0],length):
            index-=coefficient(self.suffix[part][0],length);part+=1
        row=self.rows[part];factors=self.factors[part];suffix=self.suffix[part]
        def rec(i,n,j):
            if i==len(row):
                assert n==j==0
                return [],[]
            for k in range(n+1):
                a=coefficient(factors[i],k);b=coefficient(suffix[i+1],n-k);c=comb(n,k)
                block=a*b*c
                if j>=block:j-=block;continue
                local,j=divmod(j,b*c);other,inter=divmod(j,c)
                path=self.local_select(row[i],k,local)
                roots,events=rec(i+1,n-k,other)
                places=set(choose_subset(n,k,inter));left=iter((i,v) for v in path[1:]);right=iter(events)
                merged=[next(left) if x in places else next(right) for x in range(n)]
                return [path[0]]+roots,merged
            raise ValueError('Inconsistent suffix count')
        roots,events=rec(0,length,index)
        records=[dict(failures=cells(v),labels=NODES[v]['labels'],endpoints=list(NODES[v]['endpoints'])) for v in roots]
        current=roots[:];steps=[]
        for i,v in events:
            steps.append(dict(before=cells(current[i]),after=cells(v),labels=NODES[v]['labels']))
            current[i]=v
        return dict(source=self.source,saturated=self.saturated,length=length,index=original,
                    total_at_length=total,source_part=part,records=records,steps=steps,
                    final_profile=sorted(cells(v) for v in current))
    def rank(self,obj):
        if obj.get('source')!=self.source or obj.get('saturated')!=self.saturated:raise ValueError('Population mismatch')
        raw=obj.get('records',[]);steps=obj.get('steps',[]);n=len(steps)
        def parse(x):
            if not isinstance(x,list) or any(type(i)!=int or not 0<=i<140 for i in x) or len(set(x))!=len(x):raise ValueError('Invalid violation set')
            return mask(x)
        initial=[parse(r['failures']) for r in raw]
        if len(initial)!=65 or len(set(initial))!=65:raise ValueError('Expected 65 distinct records')
        matches=[]
        for part,row in enumerate(self.rows):
            lookup={v:i for i,roots in enumerate(row) for v in roots}
            assert len(lookup)==sum(map(len,row))
            if all(v in lookup for v in initial) and len({lookup[v] for v in initial})==65:
                matches.append((part,lookup))
        if len(matches)!=1:raise ValueError('Initial profile outside selected population')
        part,lookup=matches[0];roots=[0]*65
        for v in initial:roots[lookup[v]]=v
        current=roots[:];events=[];paths=[[v] for v in roots]
        for step in steps:
            u=parse(step['before']);v=parse(step['after'])
            if u not in current:raise ValueError('Step starts from a missing record')
            i=current.index(u)
            if v not in self.edges[u]:raise ValueError('Not an allowed reduction')
            current[i]=v;events.append((i,v));paths[i].append(v)
        if any(LOW[v] for v in current):raise ValueError('History is not terminal')
        if obj.get('length')!=n:raise ValueError('Wrong length field')
        row=self.rows[part];factors=self.factors[part];suffix=self.suffix[part]
        def rec(i,ev):
            if i==65:return 0
            k=len(paths[i])-1;n=len(ev)
            lower=sum(coefficient(factors[i],t)*coefficient(suffix[i+1],n-t)*comb(n,t) for t in range(k))
            own=self.local_rank(row[i],paths[i]);remaining=[e for e in ev if e[0]!=i]
            other=rec(i+1,remaining);inter=subset_rank(n,[j for j,e in enumerate(ev) if e[0]==i])
            return lower+(own*coefficient(suffix[i+1],n-k)+other)*comb(n,k)+inter
        return sum(coefficient(s[0],n) for s in self.suffix[:part])+rec(0,events)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',choices=['all','I','II','III'],default='all')
    p.add_argument('--saturated',action='store_true')
    p.add_argument('--length',type=int)
    p.add_argument('--index',default='0')
    p.add_argument('--rank')
    a=p.parse_args();s=Histories(a.source,a.saturated)
    if a.rank:out={'rank':s.rank(json.loads(Path(a.rank).read_text()))}
    else:
        if a.length is None:p.error('--length is required without --rank')
        index=s.size(a.length)-1 if a.index=='last' else int(a.index)
        out=s.select(a.length,index)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
