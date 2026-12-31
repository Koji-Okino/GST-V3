"""Combine the two new disjoint residual contributions with v3.116."""
import limit
import four117
import sigma117


def check():
    w4 = four117.check()
    w3 = sigma117.check()
    d3 = 2*(8*117-4)-52-12-w4
    d2 = 3*d3-12-4-w3
    bound = 3*d2
    assert (d3, d2, bound) == (1772, 5284, 15852)
    print('After four quadrics', d3, 'after the first general cubic', d2)
    print('B', bound, '7B/2', 7*bound//2, '3B', 3*bound,
          '9B/2', 9*bound//2)
    return bound


if __name__ == '__main__':
    check()
