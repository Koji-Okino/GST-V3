"""Transform two saturated paths with identical unordered endpoints."""
from choose import *
from collections import deque

# Canonical two-way bridges. The other operation exchanges adjacent independent steps.
MATCH = defaultdict(list)
for number, bridge_row in enumerate(BOOK):
    a,b = bridge_row["sides"]
    MATCH[a].append((number,b))
    MATCH[b].append((number,a))


def neighbours(p):
    for i in range(len(p)-1):
        for n in range(2,min(4,len(p)-i-1)+1):
            span = p[i:i+n+1]
            for number,other in MATCH.get(span, ()):
                yield p[:i]+other+p[i+n+1:], (i,number,span,other)


def route(p,q):
    if p == q:
        return []
    pending = deque([p])
    tree = {p: None}
    while pending:
        start = pending.popleft()
        for nxt, action in neighbours(start):
            if nxt in tree:
                continue
            tree[nxt] = (start,action)
            if nxt == q:
                trail = []
                while tree[nxt] is not None:
                    nxt,act = tree[nxt]
                    trail.append(act)
                return trail[::-1]
            pending.append(nxt)
    raise AssertionError("Disconnected local paths")


def change(i,rule,before,after):
    return dict(at=i,rule=rule,remove=list(before),insert=list(after))


def group(es,steps):
    word,local = project(es,steps)
    work = list(steps)
    moves = []
    for i in range(1,len(word)):
        j = i
        while j and word[j-1] > word[j]:
            before = work[j-1:j+1]
            moves.append(change(j-1,'swap',before,before[::-1]))
            work[j-1:j+1] = before[::-1]
            word[j-1:j+1] = word[j-1:j+1][::-1]
            j -= 1
    assert work == [x for path in local for x in steps_of(path)]
    return moves,local


def replay(es,start,moves):
    work = list(map(tuple,start))
    project(es,work)
    for move in moves:
        i,rule = move['at'],move['rule']
        a,b = (list(map(tuple,move[k])) for k in ('remove','insert'))
        natural(i)
        if len(a) not in (2,3,4) or len(b) not in (2,3,4) or work[i:i+len(a)] != a:
            raise ValueError("Bad block")
        if rule == 'swap':
            word,_ = project(es,work)
            if len(a)!=2 or word[i]==word[i+1] or b!=a[::-1]:
                raise ValueError("Not an independent exchange")
        else:
            natural(rule)
            if rule >= len(BOOK):
                raise ValueError("Unknown bridge")
            x,y = map(steps_of,BOOK[rule]['sides'])
            if (a,b) not in ((x,y),(y,x)):
                raise ValueError("Unlisted replacement")
        work[i:i+len(a)] = b
        project(es,work)
    return work


def transform(a,b):
    # Population labels are immaterial once both unordered profiles are fixed.
    _,es = match('all',a['start'],a['end'])
    _,other = match('all',b['start'],b['end'])
    if es != other:
        raise ValueError("Different endpoints")
    x,y = list(map(tuple,a['steps'])),list(map(tuple,b['steps']))
    first,lhs = group(es,x)
    last,rhs = group(es,y)
    moves = first[:]
    offset = 0
    for p,q in zip(lhs,rhs):
        for i,k,f,g in route(p,q):
            moves.append(change(offset+i,k,steps_of(f),steps_of(g)))
        offset += len(q)-1
    moves.extend(change(r['at'],'swap',r['insert'],r['remove']) for r in reversed(last))
    assert replay(es,x,moves) == y
    return dict(start=list(a['start']),end=list(a['end']),initial_steps=x,target_steps=y,
                moves=moves,swaps=sum(r['rule']=='swap' for r in moves),
                bridges=sum(r['rule']!='swap' for r in moves),
                maximum_block=max((max(len(r['remove']),len(r['insert'])) for r in moves),default=0))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('first')
    parser.add_argument('second')
    args = parser.parse_args()
    print(json.dumps(transform(*(json.loads(Path(p).read_bytes())
                                 for p in (args.first,args.second))),indent=2))


if __name__ == '__main__':
    main()
