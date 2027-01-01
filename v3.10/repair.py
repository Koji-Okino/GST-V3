"""Six- and seven-bit records on N=155,156, s=62,63 with one exceptional cell.

Bits are least-significant first. Genuine graph inputs are required.
The encoder receives neither decoder history nor future time.
"""
import json
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
from checkpoint import budget, base, snapshot
from adaptive import normalized_rank

ROOT = Path(__file__).resolve().parent


def domain(n, s, t, mode):
    if n not in (155,156) or s not in (62,63) or t < s or mode not in ('six','seven'):
        raise ValueError('Require N=155 or 156, s=62 or 63, t>=s, mode=six or seven')


@lru_cache(None)
def table(mode):
    data = json.loads((ROOT/'one_cell.json').read_text())
    return dict(zip((tuple(v) for v in data['saved']), data[mode]['labels']))


def symbol(n, s, state, mode='six'):
    domain(n,s,s,mode)
    if len(state) <= 1:
        return 0
    if state[0] is not None:
        return normalized_rank(state,s)
    if len(state) == 2:
        return state[1]
    assert len(state) == 3
    return table(mode)[tuple(state)]


def encode(row_s, s, mode='six'):
    n=len(row_s);domain(n,s,s,mode)
    length=6 if mode=='six' else 7
    value=symbol(n,s,snapshot(row_s,s)[1],mode)
    assert 0 <= value < (1 << length)
    return tuple((value >> i) & 1 for i in range(length))


def cell(row_t, history, s, t, mode='six'):
    n=len(row_t);domain(n,s,t,mode)
    word, final=snapshot(row_t,t);j=final.count(None)
    if not j:
        return word,(final,)
    if history is None:
        raise ValueError('Missing history')
    gap,same=history
    if gap<44 or gap%2 or same!=(word[0]==word[1]):
        raise ValueError('Inconsistent history')
    d=(gap-44)//2;first=None if 54+2*d<=s else d
    if j==1:
        return word,((first,)+final[1:],)
    upper=min(final[j] if j<len(final) else budget(n,len(final)),(t-base(j))//2)
    if upper<d:
        raise ValueError('Empty cell')
    return word,tuple((first,)+v+final[j:] for v in combinations_with_replacement(range(d,upper+1),j-1))


def read_bits(row_t, history, s, t, mode='six'):
    _, states=cell(row_t,history,s,t,mode)
    beta=(len(states)-1).bit_length()
    hidden_three=len(states[0])==3 and states[0][0] is None
    if not hidden_three:
        return beta
    if mode=='six':
        exceptional=(len(states)==15 and states[0]==(None,2,2) and states[-1]==(None,6,6))
    else:
        exceptional=(len(states)==45)
    return beta+int(exceptional)


def recover(row_t, history, bits, s, t, mode='six'):
    word, states=cell(row_t,history,s,t,mode)
    length=read_bits(row_t,history,s,t,mode)
    if len(bits)!=length or any(v not in (0,1) for v in bits):
        raise ValueError('Wrong binary prefix')
    residue=sum(v<<i for i,v in enumerate(bits))
    labels={symbol(len(row_t),s,state,mode)%(1<<length):state for state in states}
    assert len(labels)==len(states)
    if residue not in labels:
        raise ValueError('No candidate')
    return word,labels[residue]
