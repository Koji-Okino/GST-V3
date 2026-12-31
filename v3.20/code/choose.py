"""Bidirectional indexing of endpoint pairs and of chains within a pair."""
from intervals import *
from select_history import choose_subset, subset_rank
from argparse import ArgumentParser

POPS = ('all','terminal',*NAMES)


def population(name):
    if name in NAMES:
        return (tuple((v,) for v in TOP[name]),), True
    if name in ('all','terminal'):
        return BOXES, name == 'terminal'
    raise ValueError("Unknown population")


def natural(*xs):
    if not all(type(x) is int and x >= 0 for x in xs):
        raise ValueError("Expected nonnegative integers")


def order(values, box):
    if len(values) != 65 or any(type(i) is not int or i not in ID_RANGE for i in values):
        raise ValueError("Expected 65 vertex IDs")
    vals = set(values)
    if len(vals) != 65:
        raise ValueError("Duplicate record")
    result = [vals.intersection(row) for row in box]
    if any(len(x)!=1 for x in result):
        return None
    return tuple(next(iter(x)) for x in result)


ID_RANGE = range(len(V))


def match(name, start, end):
    boxes, terminal = population(name)
    matches = [(i,r) for i,b in enumerate(boxes) if (r:=order(start,b)) is not None]
    if len(matches) != 1:
        raise ValueError("Upper profile outside population")
    part, start = matches[0]
    end = order(end, tuple(CLOSED[w] for w in start))
    if end is None or (terminal and any(LOW[u] for u in end)):
        raise ValueError("Invalid lower profile")
    return part, tuple(zip(start,end))


def pair_count(name,m,d):
    natural(m,d)
    boxes,terminal = population(name)
    return sum(suffix(b,terminal)[0][m,d] for b in boxes)


def pair_at(name,m,d,j):
    natural(m,d,j)
    boxes,terminal = population(name)
    for b in boxes:
        s = suffix(b,terminal)
        if j < s[0][m,d]:
            break
        j -= s[0][m,d]
    else:
        raise ValueError("Pair index out of range")
    out = []
    for i,row in enumerate(b):
        for e in options(row,terminal):
            a,k = STATS[e]
            block = s[i+1][m-a,d-k]
            if j < block:
                out.append(e)
                m -= a
                d -= k
                break
            j -= block
        else:
            raise AssertionError
    assert m == d == j == 0
    return tuple(out)


def pair_rank(name,start,end):
    boxes,terminal = population(name)
    part,es = match(name,start,end)
    m,d = map(sum,zip(*(STATS[e] for e in es)))
    rank = sum(suffix(b,terminal)[0][m,d] for b in boxes[:part])
    box = boxes[part]
    s = suffix(box,terminal)
    x,y = m,d
    for i,e in enumerate(es):
        for f in options(box[i],terminal):
            a,k = STATS[f]
            if f == e:
                x -= a
                y -= k
                break
            rank += s[i+1][x-a,y-k]
        else:
            raise ValueError("Pair outside selection")
    return m,d,rank,es


def coef(p,k):
    return p[k] if 0 <= k < len(p) else 0


def steps_of(path):
    return list(zip(path,path[1:]))


def project(es,steps):
    current = [w for w,u in es]
    seen = [[w] for w in current]
    word = []
    for a,b in steps:
        if type(a) is not int or type(b) is not int or a not in current or b not in EDGE[a]:
            raise ValueError("Invalid saturated step")
        i = current.index(a)
        current[i] = b
        seen[i].append(b)
        word.append(i)
    if current != [u for w,u in es]:
        raise ValueError("Wrong final profile")
    return word,tuple(map(tuple,seen))


class Chains:
    def __init__(self, es):
        self.es = es
        self.s = [[1] for _ in range(66)]
        for i in reversed(range(65)):
            self.s[i] = old.shuffle(poly(*es[i]), self.s[i+1])

    def size(self,n):
        natural(n)
        return coef(self.s[0],n)

    def block(self,i,n,k):
        return poly(*self.es[i])[k] * coef(self.s[i+1],n-k) * comb(n,k)

    def select(self,n,j):
        natural(n,j)
        if j >= self.size(n):
            raise ValueError("History index out of range")

        def choose(i,n,j):
            if i == 65:
                assert n == j == 0
                return []
            for k in range(min(n+1,len(poly(*self.es[i])))):
                count = self.block(i,n,k)
                if j < count:
                    break
                j -= count
            q,z = divmod(j,comb(n,k))
            r,h = divmod(q,self.s[i+1][n-k])
            path = [p for p in paths(*self.es[i]) if len(p)==k+1][r]
            picked = set(choose_subset(n,k,z))
            left = iter(steps_of(path))
            right = iter(choose(i+1,n-k,h))
            return [next(left) if t in picked else next(right) for t in range(n)]
        return choose(0,n,j)

    def rank(self,steps):
        word,local = project(self.es,steps)
        r = 0
        for i in reversed(range(65)):
            k = len(local[i])-1
            n = sum(t >= i for t in word)
            places = [j for j,t in enumerate(t for t in word if t >= i) if t == i]
            local_rank = [p for p in paths(*self.es[i]) if len(p)==k+1].index(local[i])
            r = sum(self.block(i,n,a) for a in range(k)) + (
                local_rank*self.s[i+1][n-k]+r)*comb(n,k) + subset_rank(n,places)
        return r


def unpack(obj):
    name = obj['population']
    m,d,j,es = pair_rank(name,obj['start'],obj['end'])
    steps = list(map(tuple,obj['steps']))
    h = Chains(es).rank(steps)
    return dict(population=name,minimum=m,spread=d,pair_index=j,length=len(steps),history_index=h)


def package(name, es, steps):
    start,end = map(list,zip(*es))
    obj = dict(population=name,start=start,end=end,steps=steps)
    obj.update(unpack(obj))
    obj['pair_count'] = pair_count(name,obj['minimum'],obj['spread'])
    obj['history_coefficients'] = Chains(es).s[0]
    used = set(start) | {b for a,b in steps}
    obj['records'] = [record(i) for i in sorted(used)]
    return obj


def idx(s,count):
    return count-1 if s == 'last' else int(s)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--population', choices=POPS, default='all')
    parser.add_argument('--minimum', type=int, default=6)
    parser.add_argument('--spread', type=int, default=3)
    parser.add_argument('--pair', default='0')
    parser.add_argument('--length', type=int)
    parser.add_argument('--index', default='0')
    parser.add_argument('--rank')
    a = parser.parse_args()
    if a.rank:
        result = unpack(json.loads(Path(a.rank).read_bytes()))
    else:
        key = a.population,a.minimum,a.spread
        es = pair_at(*key,idx(a.pair,pair_count(*key)))
        selector = Chains(es)
        n = a.minimum if a.length is None else a.length
        steps = selector.select(n,idx(a.index,selector.size(n)))
        result = package(a.population,es,steps)
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
