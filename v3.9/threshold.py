"""Sharp small-ring codes and the seven-bit short-read construction.

Bits are least-significant first. The graph API retains the inherited genuine
input convention. No future horizon or actual history enters encode().
"""
import json
from pathlib import Path
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb
from checkpoint import base,budget,snapshot
from progressive import full_bits
from adaptive import normalized_rank
ROOT=Path(__file__).resolve().parent

def domain(n,s,t,mode):
    valid=(mode=='exact' and 76<=n<=156 and 30<=s<=(63 if n<=154 else 61)) or (mode=='short' and n in (155,156) and s in (62,63))
    if not valid or t<s:raise ValueError('Outside the proved API range')

@lru_cache(None)
def table(cap,mode):
    if mode=='short':record=json.loads((ROOT/'short_reads.json').read_text())
    elif cap==8:record=json.loads((ROOT/'onset60.json').read_text())
    else:record=json.loads((ROOT/'catalog.json').read_text())[cap]
    return dict(zip(((None,a,b) for a,b in combinations_with_replacement(range(cap+1),2)),record['labels']))

def symbol(n,s,state,mode='exact'):
    domain(n,s,s,mode)
    if len(state)<=1:return 0
    if state[0] is not None:return normalized_rank(state,s)
    if len(state)==2:return state[1]
    assert len(state)==3
    return table(budget(n,3),mode)[tuple(state)]

def encode(row_s,s,mode='exact'):
    n=len(row_s);domain(n,s,s,mode)
    length=7 if mode=='short' else full_bits(n,s)
    value=symbol(n,s,snapshot(row_s,s)[1],mode)
    assert 0<=value<1<<length
    return tuple(value>>i&1 for i in range(length))

def cell(row_t,history,s,t,mode='exact'):
    n=len(row_t);domain(n,s,t,mode);word,final=snapshot(row_t,t)
    j=final.count(None)
    if not j:return word,(final,)
    if history is None:raise ValueError('Missing history')
    gap,same=history
    if gap<44 or gap%2 or same!=(word[0]==word[1]):raise ValueError('Inconsistent history')
    d=(gap-44)//2;first=None if 54+2*d<=s else d
    if j==1:return word,((first,)+final[1:],)
    upper=min(final[j] if j<len(final) else budget(n,len(final)),(t-base(j))//2)
    if upper<d:raise ValueError('Empty cell')
    states=tuple((first,)+v+final[j:] for v in combinations_with_replacement(range(d,upper+1),j-1))
    return word,states

def read_bits(row_t,history,s,t,mode='exact'):
    _,states=cell(row_t,history,s,t,mode);bits=(len(states)-1).bit_length()
    return 7 if mode=='short' and bits==6 else bits

def recover(row_t,history,bits,s,t,mode='exact'):
    word,states=cell(row_t,history,s,t,mode)
    length=read_bits(row_t,history,s,t,mode)
    if len(bits)!=length or any(v not in (0,1) for v in bits):raise ValueError('Wrong prefix')
    residue=sum(v<<i for i,v in enumerate(bits))
    lookup={symbol(len(row_t),s,state,mode)%(1<<length):state for state in states}
    assert len(lookup)==len(states)
    if residue not in lookup:raise ValueError('No candidate')
    return word,lookup[residue]
