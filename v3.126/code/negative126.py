"""Isolated changes to copies of certificate rows, normalization and polynomials."""
import limit
from copy import deepcopy
import json
import poles126 as p
from direction126 import R, z,s,w,compress,strip,construct

def reject(name, trial):
    try:
        trial()
    except AssertionError:
        print('Rejected:',name)
    else:
        raise RuntimeError('Undetected: '+name)

def run():
    words=json.loads((p.ROOT/'data'/'remaining124.json').read_text())
    W=words[0][1]
    def verify(word=W,pole='I'):
        return p.check(0,pole,word,'IN',details=True)
    assert verify()
    reject('real order',lambda:verify(W.replace('GN','NG')))
    reject('sign on a visible letter',lambda:verify(W.replace('k','K')))
    original=p.PROOFS
    def change(idx,label,edit):
        try:
            p.PROOFS=deepcopy(original)
            cert=p.PROOFS[0,'I'][2][idx]
            edit(cert)
            reject(label,verify)
        finally:
            p.PROOFS=original
    change(0,'common-sum weight',lambda c:c[2].__setitem__(0,1))
    change(1,'strict negative weight',lambda c:c[3].__setitem__(0,-1))
    change(2,'empty strict support',lambda c:c[3].clear() or c[3].extend([0]*12))
    change(3,'positive gap weight',lambda c:c[3].__setitem__(0,3))
    assert verify()
    reject('mixed parity',lambda:compress(1+s))
    reject('zero determinant',lambda:strip(R.constant(0),z))
    assert compress(s**3+s)==s+1 and strip((z-1)**3*w,z-1) in [w,-w]
    print('Eight altered inputs rejected. Original and positive controls passed.')
if __name__=='__main__':
    run()
