"""Select any one of the 20 six-bit exception locations, or the seven-bit X."""
from functools import lru_cache
from pathlib import Path
import json
import v310_repair as inherited
from checkpoint import snapshot
ROOT=Path(__file__).resolve().parent


@lru_cache(None)
def catalog():
    data=json.loads((ROOT/'classification.json').read_text())
    states=[tuple(s) for s in data['states']]
    result={r['name']:(6,dict(zip(states,r['labels'])),frozenset(states[i] for i in r['vertices']))
            for r in data['cells'] if r['six_status']=='possible'}
    old=json.loads((ROOT/'one_cell.json').read_text())
    result['X']=(7,dict(zip(states,old['seven']['labels'])),frozenset(states))
    return result


def validate(n,s,t,target):
    inherited.domain(n,s,t,'six')
    if target not in catalog():raise ValueError('Unsupported exception location')


@lru_cache(maxsize=50000)
def cell(row_t,history,s,t):
    return inherited.cell(row_t,history,s,t)


def symbol(n,s,state,target):
    validate(n,s,s,target)
    if len(state)==3 and state[0] is None:return catalog()[target][1][tuple(state)]
    return inherited.symbol(n,s,state,'six')


def encode(row_s,s,target='T_6,2'):
    validate(len(row_s),s,s,target)
    length=catalog()[target][0];value=symbol(len(row_s),s,snapshot(row_s,s)[1],target)
    assert 0<=value<1<<length
    return tuple((value>>i)&1 for i in range(length))


def read_bits(row_t,history,s,t,target='T_6,2'):
    validate(len(row_t),s,t,target)
    _,states=cell(row_t,history,s,t)
    return (len(states)-1).bit_length()+int(frozenset(states)==catalog()[target][2])


def recover(row_t,history,bits,s,t,target='T_6,2'):
    length=read_bits(row_t,history,s,t,target)
    if len(bits)!=length or any(v not in (0,1) for v in bits):raise ValueError('Wrong binary prefix')
    word,states=cell(row_t,history,s,t);residue=sum(v<<i for i,v in enumerate(bits))
    choices={symbol(len(row_t),s,state,target)%(1<<length):state for state in states}
    assert len(choices)==len(states)
    if residue not in choices:raise ValueError('No candidate')
    return word,choices[residue]
