"""Check a single homogeneous separator for both cones against 40 earlier centers."""
import limit
from centers import h,j,n,o,r,p,z,X,Y,i,l,cancel

def verify():
    # On z=0 only n,o,r,h,p,j enter. Every substitution below gives
    # necessary equations on a dense chart, not a defining ideal.
    W=n*o*(n-o)*(n+o)*(r-h)*(p-j)
    sigma={n:-o,o:-n,r:-p,p:-r,h:-j,j:-h,i:-l,l:-i,X:Y+l,Y:X+i}
    assert cancel(W.xreplace(sigma)+W)==0
    old={'104 Lambda':{n:0,o:0}, '105 Omega':{n:0,o:0}, '105 Xi':{o:-n}}
    for s in ('+','-'):                           # v3.105 (62)
        old['105 A'+s]={o:0}
        old['105 B'+s]={n:0}
    old['106 Gamma']={o:n}                       # v3.106 (46)
    old['106 GammaPrime']={n:0,o:0}              # v3.106 (54)
    for group,count in (('V',8),('Pi',4)):       # v3.106 (50), (57a)
        for k in range(1,count+1):
            old['106 '+group+str(k)]={o:n}
    for k in (1,2):
        old['107 S'+str(k)]={n:0,o:0}            # v3.107 (33)
    old['108 Sigma']={o:n}                       # v3.108 (40)
    for s in ('',' reflected'):
        for label in ('R','T','U','V','W'):
            old['108 '+label+s]={o:n}
        old['108 Z*'+s]={n:0,o:0}                # v3.108 (50)
        old['108 S*'+s]={o:n}
    old['108 D*']={r:h}
    old['108 D* reflected']={p:j}
    assert len(old)==40
    for label,relations in old.items():
        assert cancel(W.xreplace(relations))==0,label
    d={r:0,p:0,h:n-o,j:n*(n-o)/o,X:0,i:0,l:0}
    target=n**2*(n-o)**3*(n+o)
    assert cancel(W.xreplace(d)-target)==0 and target!=0
    assert cancel(W.xreplace(sigma).xreplace(d)+target)==0
    assert X.xreplace(d)==0 and X.xreplace(sigma).xreplace(d)==Y
    print('Separator vanishes on all 40 earlier centers and is generically nonzero on both cones.')
    print('The cones are distinct by the X coordinate.')
if __name__=='__main__':
    verify()
