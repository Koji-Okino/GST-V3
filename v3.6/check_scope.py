"""Check the three-candidate example outside Theorem 3's symbolic family.

This release check uses the inherited graph evolution and codec. It is an
author-side scope check, not independent verification of the classifications.
Run with assertions enabled: python -B check_scope.py
"""
import resource
from itertools import combinations_with_replacement

LIMIT_BYTES = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT_BYTES, LIMIT_BYTES))

from adaptive import cell_info, encode, minimum_residue_bits, recover
from checkpoint import snapshot
from v30_model import jump, start


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    n, s, t, d = 149, 58, 104, 2
    ranks = []
    final_rows = set()
    for y2, y3 in combinations_with_replacement(range(d, 4), 2):
        gaps = (44 + 2 * d, 32 + 2 * (y2 - d), 32 + 2 * (y3 - y2))
        initial = start(n, (1, 2, 4, 1), gaps)
        saved, final = jump(initial, s), jump(initial, t)
        final_rows.add(bytes(final))
        stream = encode(saved, s)
        info = cell_info(final, (48, False), s, t)
        ranks.append(sum(bit << i for i, bit in enumerate(stream)))
        assert info['cardinality'] == 3
        assert info['lower_bits'] == 2
        assert info['width'] == 10 and info['read_bits'] == 4
        assert info['shift'] == 0
        assert recover(final, (48, False), stream[:4], s, t) == snapshot(saved, s)
    assert len(final_rows) == 1
    assert ranks == [5, 8, 9]
    assert minimum_residue_bits(ranks) == 3
    assert len({r % 4 for r in ranks}) == 2
    assert len({r % 8 for r in ranks}) == 3
    print('PASS: N=149, s=58, t=104, d=2; Q=3; ranks=5,8,9; '
          'cardinality lower bound=2; exact minimum prefix=3; arithmetic read=4.')


if __name__ == '__main__':
    main()
