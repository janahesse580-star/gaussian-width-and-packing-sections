"""Exact small-ball probability checks in odd dimension."""
from fractions import Fraction as Q
from math import comb, log
if not __debug__:
    raise SystemExit("Enable assertions")


def ball(m, s):
    # Lens integral, integrated in the radial variable before evaluation.
    k = (m-1)//2
    assert m == 2*k+1
    row = [Q((-1)**j*comb(k, j), 2*j+1) for j in range(k+1)]
    z = sum(row)
    return s**m*(1-sum(a*(s/2)**(2*j+1)*m/(m+2*j+1)
                        for j, a in enumerate(row))/z)


for m in (1, 3, 5, 11, 21, 51, 101, 201):
    assert ball(m,Q(2)) == 1 and ball(m,Q(0)) == 0
    for s in (Q(1, 10),Q(1, 2),Q(3, 4),Q(1),Q(5, 4),Q(7, 5)):
        x = ball(m,s)
        t = s*s
        assert 0 < x <= 1 and x*x <= (t*(1-t/4))**m
        if m == 1:
            assert x == s-s*s/4
    x = ball(m,Q(1))
    print("dimension %3d   -log probability at radius 1 divided by m    %.8f" %
          (m,(log(x.denominator)-log(x.numerator))/m))
print("PASS")
