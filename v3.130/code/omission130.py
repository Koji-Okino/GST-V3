"""Test the recursive certificate by omitting one facet at a time."""
import limit
from volume130 import supports, volume, maximizing, NORMALS5, NORMALS4

def audit(polys,normals,expected):
    points,blocks=[],[]
    for poly in polys:
        blocks.append(((1<<len(poly))-1)<<len(points))
        points.extend(poly)
    masks=[sum(maximizing(b,points,n) for b in blocks) for n in normals]
    # A complete list in reverse order must still pass.
    assert volume(points,blocks,masks[::-1])==expected
    failures=0
    for i in range(len(normals)):
        try:
            volume(points,blocks,masks[:i]+masks[i+1:])
        except AssertionError as exc:
            tb=exc.__traceback__
            while tb.tb_next: tb=tb.tb_next
            assert tb.tb_frame.f_code.co_name=='certify'
            failures+=1
    assert failures==len(normals)
    print('Dimension',len(polys),'full list in reverse order OK, single omissions rejected',failures,'of',len(normals))

if __name__=='__main__':
    f,g=supports()
    audit(f,NORMALS5,((375,1247,1510,776,140),2211660))
    audit(g,NORMALS4,((52,125,100,27),17941))
