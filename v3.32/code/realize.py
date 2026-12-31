"""Construct a history minimizing the number of changed background records."""
from records import *
from query import classify
import argparse

def realize(profile,pair=(497,2,139),record=3):
    t=tuple(profile);assert len(t)==5 and all(type(x)==int for x in t)
    a,b,c,e,f=t
    if min(t)<0 or not(c+f<=a<=41 and b+e<=41-a and 2*b>=a+e+2 and 2*c>=42-a+f):
        return dict(status='outside_inequality_domain',profile=t)
    if tuple(pair) not in UNIVERSAL:return dict(status='outside_local_pair_domain',pair=pair)
    if forbidden(t):return dict(status='not_realizable',profile=t,reason='The profile would require two isolated background events.')
    matching=matching_residual(FULL,t)
    if matching is not None:
        obj=construct(t,witness=matching,pair=pair);minimum=0;locations=[]
    else:
        locations=[r for r in RECORDS if single_change(t,r) is not None];minimum=1
        assert 3 in locations
        if record not in locations:return dict(status='unavailable_single_change_record',profile=t,minimum_changed_records=1,admissible_single_change_records=locations,requested_record=record)
        obj=construct(t,rec=record,pair=pair)
    result=classify(obj);assert result['universal']
    return dict(status='realized',profile=t,pair=pair,minimum_changed_records=minimum,
                admissible_single_change_records=locations,changed_background_records=sorted(int(k) for k,x in obj['intervals'].items() if k!='6' and x[2]!=x[3]),
                history=obj,classification=result)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('profile',nargs=5,type=int,metavar='COUNT');p.add_argument('--record',type=int,default=3)
    p.add_argument('--pair',nargs=3,type=int,default=[497,2,139],metavar=('LOWER','P','Q'))
    p.add_argument('--out',type=Path);args=p.parse_args();answer=realize(args.profile,args.pair,args.record)
    if args.out and answer['status']=='realized':
        args.out.write_text(json.dumps(answer.pop('history'),indent=2,sort_keys=True)+'\n');answer['history_file']=str(args.out)
    print(json.dumps(answer,indent=2,sort_keys=True))
