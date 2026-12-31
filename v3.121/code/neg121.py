"""Run named rejection tests on a temporary copy. Run with python3 -B."""
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from hashlib import sha256
import io
import json
import runpy
import shutil
import sys
import traceback

if not __debug__:
    raise RuntimeError('Use Python with assertions enabled.')
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
PARTS=('code','data','results')
LOGS=('scale121','family121','boundary121','three121','direct121','crosscheck121')


def snapshot(root):
    return {p.relative_to(root):sha256(p.read_bytes()).hexdigest()
            for section in PARTS for p in (root/section).rglob('*')
            if p.is_file() and '__pycache__' not in p.parts}


def reject(test,source,token):
    # A different assertion, a crash or an unrelated script failure is an error.
    try:
        with redirect_stdout(io.StringIO()):
            test()
    except AssertionError as err:
        frame=traceback.extract_tb(err.__traceback__)[-1]
        assert Path(frame.filename).name==source and token in (frame.line or ''),frame
        return
    raise AssertionError('The altered input was accepted')


def run(tmp):
    sys.path.insert(0,str(tmp/'code'))
    import three121 as t
    import replay
    assert t.DATA.resolve()==tmp/'data' and replay.ROOT.resolve()==tmp
    for name in LOGS:replay.check(name,tmp)
    print('Original checks passed:',*LOGS,flush=True)

    def check_group(group):
        data=t.read('three_'+group)
        if group=='linear':
            t.validate(t.orders[1],data['1'])
        elif group=='left':
            runpy.run_path(str(tmp/'code'/'direct121.py'),run_name='__main__')
        else:
            i,w,d,*args=data[0]
            if group=='pairs':
                t.check_bilinear(w,d,*args)
            elif group=='joint':
                t.verify_rows(t.triple(w,d),args[0])
            elif group=='signs':
                q,r,sub=args
                t.verify_masks(w,d,[[q,r,mask,c] for mask,c in sub],False)
            else:
                assert group=='sectors'
                t.verify_masks(w,d,args[0],True)

    accepted=[]
    def case(group,name,path,act,token,source='three121.py'):
        file=tmp/'data'/('three_'+group+'.json')
        original=file.read_bytes()
        document=json.loads(original)
        item=document
        for key in path:item=item[key]
        act(item)
        assert document!=json.loads(original)
        try:
            file.write_text(json.dumps(document,separators=(',',':'))+'\n',encoding='ascii')
            reject(lambda:check_group(group),source,token)
        finally:
            file.write_bytes(original)
        assert file.read_bytes()==original
        accepted.append(name)
        print(group,name,'rejected',flush=True)

    def setat(i,v):return lambda row:row.__setitem__(i,v)
    def add(i):return lambda row:row.__setitem__(i,row[i]+1)
    def negate(i):return lambda row:row.__setitem__(i,-row[i])
    def duplicate(rows):rows[1]=rows[0]
    def repeat_index(rows):rows[1][0]=rows[0][0]
    def repeat_pole(row):row[1]=row[0]

    case('linear','strict-sign',['1',0,3],negate(3),'min(coeff','double119.py')
    case('linear','coefficient',['1',0,3],add(3),'row.get(x,0)','double119.py')
    case('linear','outside-pole',['1',0],setat(2,'M'),'q in D','double119.py')
    case('pairs','strict-sign',[0,5,0],negate(1),'c>0','four120.py')
    case('pairs','coefficient',[0,5,0],add(1),'not any(total)','four120.py')
    case('pairs','duplicate-index',[0,5],repeat_index,'last<idx','four120.py')
    case('joint','coefficient',[0,3,0],add(1),'not any(accumulator)')
    case('joint','weak-sign',[0,3,161],negate(1),'or v>0')
    case('joint','no-strict-term',[0],setat(3,[[1266,1]]),'coefficients[0][0]<')
    for group,idx,mask,cert,weak in [('signs',5,0,1,67),('sectors',3,2,3,90)]:
        path=[0,idx]
        case(group,'coefficient',path+[0,cert,0],add(1),'not any(accumulator)')
        case(group,'weak-sign',path+[0,cert,weak],negate(1),'or v>0')
        case(group,'missing-mask',path,lambda seq:seq.pop(),'not remaining')
        case(group,'overlap',path,duplicate,'part<=remaining')
        case(group,'mask-domain',path+[0,mask],setat(0,9),'len(mask)==size')
        case(group,'mask-length',path+[0,mask],lambda seq:seq.pop(),'len(mask)==size')
    case('sectors','repeated-pole',[0,3,0],repeat_pole,'q!=r')
    case('sectors','reverse-order',[0,3,0],setat(1,'L'),'poles[(h+1)%3]==r')
    case('left','substitution',[0],setat(1,'AGkNbHMj'),'ss==set','direct121.py')
    assert len(accepted)==24
    # A separate pass through the newly reconstructed systems. Cache only
    # the input set to this stage. Each mutated file is read from disk.
    import crosscheck121 as cross
    assert cross.data.resolve()==tmp/'data'
    with redirect_stdout(io.StringIO()):
        before_branches=cross.filtered()
    assert len(before_branches)==178
    original_filter = cross.filtered
    original_group = check_group
    try:
        cross.filtered = before_branches.copy
        check_group = lambda group: cross.main()
        for group,path in [('pairs',[0,5,0]),('joint',[0,3,0]),
                           ('signs',[0,5,0,1,0]),('sectors',[0,3,0,3,0])]:
            case(group,'cross-coefficient',path,add(1),'not any(poly.values())','crosscheck121.py')
        case('signs','cross-missing',[0,5],lambda seq:seq.pop(),'assert sum(all','crosscheck121.py')
        case('sectors','cross-overlap',[0,3],duplicate,'assert sum(all','crosscheck121.py')
    finally:
        cross.filtered = original_filter
        check_group = original_group
    assert len(accepted)==30
    for task,a,b in [('scale121',b'101: 26.',b'101: 27.'),
                     ('family121',b'128*w**6',b'129*w**6'),
                     ('boundary121',b'45992',b'45994')]:
        path=tmp/'results'/(task+'.log')
        old=path.read_bytes()
        assert old.count(a)==1
        try:
            path.write_bytes(old.replace(a,b))
            reject(lambda:replay.check(task,tmp),'replay.py','assert out==')
        finally:
            path.write_bytes(old)
        print(task,'altered-log rejected',flush=True)
    for name in LOGS:replay.check(name,tmp)
    print('Restored checks passed:',*LOGS)


if __name__=='__main__':
    before=snapshot(ROOT)
    with TemporaryDirectory(prefix='gst121_') as temp:
        tmp=Path(temp).resolve()
        for part in PARTS:
            shutil.copytree(ROOT/part,tmp/part,ignore=shutil.ignore_patterns('__pycache__'))
        assert snapshot(tmp)==before
        run(tmp)
        assert snapshot(tmp)==before
    assert snapshot(ROOT)==before
    print('30 data mutations and 3 altered logs rejected. All original files unchanged.')
