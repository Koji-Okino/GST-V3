"""Exact ordered record-3 paths for the 1,962 one-change GST profiles."""
from records import *
from query import classify
from itertools import product
import csv,io,struct

SUPPORT=tuple([(i,j) for i in range(3) for j in (3,4,5)]+[(i,j) for i in (4,5,6) for j in range(3)])
WORD,REL,WORDS=event_poset(273,247)
assert WORD==(270,271,265,267) and REL==((1,2),(1,3))
ORDERS=tuple(tuple(WORD.index(e) for e in w) for w in WORDS)
REMAIN=FULL^(1<<RECORDS.index(3))
FORWARD=((0,3),(0,4),(1,3),(1,4))
REVERSE=tuple((j,i) for i,j in FORWARD)
FMASK=sum(1<<(8*i+j) for i,j in FORWARD)
RMASK=sum(1<<(8*i+j) for i,j in REVERSE)

def unit(m):
    i,j=m
    return (int(i<=2),int(i==5 and j==1),int(i in (1,2) and j==4),int(i==6 and j==0),int(i==0 and j==5))

@cache
def local_table():
    found=[{} for _ in range(64)];accepted=0
    U={m:unit(m) for m in SUPPORT}
    for marks in product(SUPPORT,repeat=4):
        if not all(marks[i][0]<=marks[j][0] and marks[i][1]<=marks[j][1] for i,j in REL):continue
        accepted+=1
        first=[i for i,w in enumerate(ORDERS) if all(marks[w[k]][0]<=marks[w[k+1]][0] for k in range(3))]
        second=[i for i,w in enumerate(ORDERS) if all(marks[w[k]][1]<=marks[w[k+1]][1] for k in range(3))]
        t=tuple(sum(U[m][k] for m in marks) for k in range(5))
        for i in first:
            for j in second:found[8*i+j].setdefault(t,marks)
    table=tuple(tuple((t,marks) for t,marks in sorted(row.items())) for row in found)
    return table,accepted

def one_change_profiles():
    rows=list(csv.DictReader(io.StringIO((ROOT/'data/v332_profiles.csv').read_text())))
    all_profiles=formal_profiles();assert [tuple(int(r[k]) for k in ('a','b','c','e','f')) for r in rows]==all_profiles
    assert Counter(int(r['min_changes']) for r in rows)=={0:10683,1:1962,-1:11}
    out=[]
    for t,r in zip(all_profiles,rows):
        if int(r['min_changes'])==1:
            assert not forbidden(t) and matching_residual(FULL,t) is None
            out.append(t)
    assert len(out)==1962
    return tuple(out)

@cache
def find_pair(t,pair):
    i,j=pair
    if not (0<=i<8 and 0<=j<8):return None
    for index,(u,marks) in enumerate(local_table()[0][8*i+j]):
        w=matching_residual(REMAIN,tuple(a-b for a,b in zip(t,u)))
        if w is not None:return index,*w
    return None


def enumerate_profiles():
    rows=[];certificate=[]
    for t in one_change_profiles():
        mask=0
        for i,j in product(range(8),repeat=2):
            w=find_pair(t,(i,j))
            if w is not None:mask|=1<<(8*i+j);certificate.append((t,8*i+j,w))
        assert mask in (FMASK,RMASK,FMASK|RMASK)
        rows.append((t,mask))
    return rows,certificate


def csv_bytes(rows):
    return ('a,b,c,e,f,ordered_pair_mask,direction_class\n'+''.join(','.join(map(str,(*t,m,'both' if m==FMASK|RMASK else 'forward_only' if m==FMASK else 'reverse_only')))+'\n' for t,m in rows)).encode()


def certificate_bytes(rows):
    out=bytearray(b'G333P001'+struct.pack('<IHH',len(rows),64,14))
    for t,paircode,w in rows:out.extend(bytes([*t,paircode])+struct.pack('<4H',*w))
    return bytes(out)


def read_certificate():
    raw=(ROOT/'data/path_pair_witnesses.bin').read_bytes()
    assert raw[:8]==b'G333P001' and struct.unpack_from('<IHH',raw,8)==(11544,64,14)
    assert len(raw)==16+11544*14
    out=[]
    for k in range(11544):
        row=raw[16+k*14:16+(k+1)*14];t=tuple(row[:5]);p=row[5];w=struct.unpack('<4H',row[6:]);assert p<64
        out.append((t,p,w))
    keys=[(t,p) for t,p,w in out];assert keys==sorted(set(keys))
    return out


def lift(mark,retained):
    d=case(*retained);i,j=mark
    return ({4:4,5:min(d['J']),6:max(d['J'])+1}.get(i,i),j)


def build_history(t,pair,witness=None,retained=(497,2,139)):
    t=tuple(t);pair=tuple(pair);retained=tuple(retained)
    w=find_pair(t,pair) if witness is None else witness
    assert w is not None
    index,A,AC,BC=w;u,local=local_table()[0][8*pair[0]+pair[1]][index]
    residual=tuple(a-b for a,b in zip(t,u));assert min(residual)>=0
    a,b,c,e,f=residual;N=SUMS[REMAIN]
    assert A&REMAIN==A and AC&A==AC and BC&(REMAIN^A)==BC
    assert SUMS[A]==a and c<=SUMS[AC]<=a-f and b<=SUMS[BC]<=N-a-e
    marks=chain_marks(REMAIN,residual,(A,AC,BC),retained)
    marks.update({(3,event):lift(mark,retained) for event,mark in zip(WORD,local)})
    verify_marks(marks,t,*retained)
    H=case(*retained)['H'];intervals={'6':[571,*retained]};obj=dict(ideal='III',digits={},intervals=intervals)
    for side,name in enumerate(('first','second')):
        events=[]
        for rec,(upper,lower) in CANON.items():
            _,_,words=event_poset(upper,lower);path=pair[side] if rec==3 else 0;word=words[path]
            cuts=[marks[rec,event][side] for event in word];assert cuts==sorted(cuts)
            intervals.setdefault(str(rec),[upper,lower,None,None])[2+side]=path
            events.extend((cut,rec,k) for k,cut in enumerate(cuts))
        events.sort();history=[]
        for cut in range(H+1):
            history.extend(rec for c,rec,k in events if c==cut)
            if cut<H:history.append(6)
        obj[name]=history
    assert sorted(int(r) for r,x in intervals.items() if r!='6' and x[2]!=x[3])==[3]
    assert intervals['3'][2:]==list(pair)
    return obj


def local_graph():
    T=paths(273,247);assert len(T)==8 and not active(273,247)
    E=edits(T,book({}));G=[[] for _ in T]
    for (i,j),(a,b,c) in E.items():
        assert b-a==c-a==2
        G[i].append(j)
    D=[[bfs(G,i)[j] for j in range(8)] for i in range(8)]
    for i,j in product(range(8),repeat=2):
        rank={e:k for k,e in enumerate(WORDS[j])}
        assert D[i][j]==sum(rank[a]>rank[b] for a,b in combinations(WORDS[i],2))
    assert len(E)==18
    return dict(paths=T,event_words=WORDS,edges=sorted((i,j) for i,j in E if i<j),distances=D,variable_rows=[])


def realize(t,pair=None,retained=(497,2,139)):
    t=tuple(t);retained=tuple(retained)
    if len(t)!=5 or any(type(x)!=int for x in t):return dict(status='invalid_profile')
    a,b,c,e,f=t
    if min(t)<0 or not(c+f<=a<=41 and b+e<=41-a and 2*b>=a+e+2 and 2*c>=42-a+f):return dict(status='outside_inequality_domain',profile=t)
    if retained not in UNIVERSAL:return dict(status='outside_retained_pair_domain')
    if forbidden(t):return dict(status='not_realizable',profile=t)
    if matching_residual(FULL,t) is not None:return dict(status='matching_profile',profile=t,minimum_changed_records=0)
    if pair is not None and (len(pair)!=2 or any(type(x)!=int or not 0<=x<8 for x in pair)):return dict(status='outside_record_path_domain')
    permitted=[(i,j) for i,j in product(range(8),repeat=2) if find_pair(t,(i,j)) is not None]
    if pair is None:pair=(0,3) if (0,3) in permitted else (3,0)
    pair=tuple(pair)
    if pair not in permitted:return dict(status='unavailable_record_path_pair',profile=t,requested_pair=pair,admissible_record_path_pairs=permitted)
    obj=build_history(t,pair,retained=retained);answer=classify(obj);assert answer['universal']
    return dict(status='realized',profile=t,retained_pair=retained,record_path_pair=pair,admissible_record_path_pairs=permitted,
                local_record3_distance=local_graph()['distances'][pair[0]][pair[1]],minimum_changed_records=1,changed_background_records=[3],history=obj,classification=answer)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('profile',nargs=5,type=int);p.add_argument('--record-pair',nargs=2,type=int);p.add_argument('--retained-pair',nargs=3,type=int,default=[497,2,139]);p.add_argument('--out',type=Path)
    args=p.parse_args();answer=realize(args.profile,args.record_pair,args.retained_pair)
    if args.out and answer['status']=='realized':args.out.write_text(json.dumps(answer.pop('history'),indent=2,sort_keys=True)+'\n');answer['history_file']=str(args.out)
    print(json.dumps(answer,indent=2,sort_keys=True))
