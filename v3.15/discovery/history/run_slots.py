from footprint import *
masks={
'61a':({61,3},{64,78,109},33),
'61b':({61,16},{64,78,109},33),
'61c':({61},{64,78,109},None),
'62a':({62,18},{3,16,101,110},34),
'62b':({62,64,78},{109},34),
'62c':({62},set(),None),
'11':({11},set(),None),'12':({12},set(),None),'13':({13},set(),None),'79':({79},set(),None),'96':({96},set(),None)}
if __name__=='__main__':
 for key,(force,opt,avoid) in masks.items():
    G=(U-force-opt)|({avoid} if avoid else set())
    r=prime(G,ALL-G,'slot'+key,100)
