"""Realize one universal aggregate profile, or explain its exclusion."""
from model import *
from verify import read_certificate
from query import classify
import fixed,argparse


def realize(profile,pair=(497,2,139),matching=False):
    t=tuple(profile);assert len(t)==5 and all(type(x)==int and x>=0 for x in t)
    a,b,c,e,f=t
    if not(a<=41 and c+f<=a and b+e<=41-a and 2*b>=a+e+2 and 2*c>=42-a+f):
        return dict(status='outside_inequality_domain',profile=t)
    if tuple(pair) not in UNIVERSAL:return dict(status='outside_local_pair_domain',pair=pair)
    if forbidden(t):
        return dict(status='not_realizable',profile=t,reason='Two boundary singletons would require two isolated background events; at most one exists.')
    if matching:
        w=fixed.find(t)
        if w is None:return dict(status='requires_background_path_change',profile=t)
        obj=fixed.build(t,w,*pair)
    else:
        choices=dict(read_certificate())[t];marks=marks_from_choices(choices,*pair)
        verify_marks(marks,t,*pair);obj=actual_history(marks,*pair)
    answer=classify(obj);assert answer['universal']
    return dict(status='realized',profile=t,pair=pair,history=obj,classification=answer,
                changed_background_records=[int(k) for k,x in obj['intervals'].items() if k!='6' and x[2]!=x[3]])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profile',nargs=5,type=int,metavar='COUNT')
    parser.add_argument('--pair',nargs=3,type=int,default=[497,2,139],metavar=('LOWER','P','Q'))
    parser.add_argument('--matching',action='store_true')
    parser.add_argument('--out',type=Path)
    args=parser.parse_args();answer=realize(args.profile,args.pair,args.matching)
    if args.out and answer['status']=='realized':
        args.out.write_text(json.dumps(answer.pop('history'),indent=2,sort_keys=True)+'\n')
        answer['history_file']=str(args.out)
    print(json.dumps(answer,indent=2,sort_keys=True))
