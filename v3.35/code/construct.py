"""Construct histories from the v3.34 capacity certificate."""
import json
from functools import cache
import criterion as C
import path_pairs as P


def masks(word, records):
    groups = [0, 0, 0, 0]
    for rec, color in zip(records, word):
        groups[color] |= 1 << C.RECORDS.index(rec)
    return groups[0] | groups[1], groups[0], groups[2]


@cache
def witness(t, direction):
    t = tuple(t)
    pair = (0, 3) if direction == 'forward' else (3, 0)
    status = C.closed(t)
    if status['status'] != 'one_change' or not (status['pair_mask'] >> (8*pair[0]+pair[1]) & 1):
        return None
    rest = C.engines()[1]
    local = P.local_table()[0][8*pair[0]+pair[1]]
    for u in C.mixed_local(direction):
        residual = tuple(x-y for x, y in zip(t, u))
        if rest.count(residual):
            q, word = rest.witness(residual)
            index = next(i for i, (value, marks) in enumerate(local) if value == u)
            return (index, *masks(word, C.REST))
    raise AssertionError('Closed predicate has no capacity witness')


def history(t, direction, retained=(497, 2, 139), saved_witness=None):
    pair = (0, 3) if direction == 'forward' else (3, 0)
    w = witness(tuple(t), direction) if saved_witness is None else saved_witness
    if w is None:
        raise ValueError('Direction is unavailable')
    return P.build_history(tuple(t), pair, w, tuple(retained))


def matching_history(t, retained=(497, 2, 139)):
    q, word = C.engines()[0].witness(tuple(t))
    return P.construct(tuple(t), witness=masks(word, C.RECORDS), pair=tuple(retained))


def realize(t, direction=None, retained=(497, 2, 139)):
    t, retained = tuple(t), tuple(retained)
    result = dict(profile=t, **C.closed(t))
    if retained not in P.UNIVERSAL:
        return dict(status='outside_retained_pair_domain', profile=t)
    if result['status'] in ('outside_domain', 'impossible'):
        return result
    if result['status'] == 'matching':
        result['history'] = matching_history(t, retained)
    else:
        if direction is None:
            direction = 'reverse' if result['direction'] == 'reverse_only' else 'forward'
        if direction not in ('forward', 'reverse'):
            return dict(status='invalid_direction', profile=t)
        w = witness(t, direction)
        if w is None:
            return dict(status='unavailable_direction', profile=t, requested_direction=direction,
                        available_direction=result['direction'])
        result['selected_direction'] = direction
        result['certificate'] = w
        result['history'] = history(t, direction, retained, w)
    result['classification'] = P.classify(result['history'])
    assert result['classification']['universal']
    return result


def examples():
    out = []
    for t in C.FORWARD_EXCEPTIONS + C.REVERSE_EXCEPTIONS + (C.EXTRA, (15, 9, 14, 0, 1), (14, 26, 14, 1, 0)):
        for direction in ('forward', 'reverse'):
            out.append(dict(request=dict(profile=t, direction=direction), result=realize(t, direction)))
    for retained in P.UNIVERSAL:
        out.append(dict(request=dict(profile=C.EXTRA, retained_pair=retained), result=realize(C.EXTRA, retained=retained)))
    for t in [(20, 21, 20, 0, 0), (20, 20, 19, 1, 1), (0, 0, 0, 0, 0)]:
        out.append(dict(request=dict(profile=t), result=realize(t)))
    return out


if __name__ == '__main__':
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profile', nargs=5, type=int)
    parser.add_argument('--direction', choices=('forward', 'reverse'))
    parser.add_argument('--retained-pair', nargs=3, type=int, default=[497, 2, 139])
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    answer = realize(args.profile, args.direction, args.retained_pair)
    if args.out and 'history' in answer:
        args.out.write_text(json.dumps(answer.pop('history'), indent=2, sort_keys=True)+'\n')
        answer['history_file'] = str(args.out)
    print(json.dumps(answer, indent=2, sort_keys=True))
