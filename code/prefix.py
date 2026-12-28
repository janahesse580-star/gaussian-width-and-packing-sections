"""Rational checks of sorted weight inequalities on cube simplexes."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

if not __debug__:
    raise SystemExit("Enable assertions")


def dot(x, y):
    return sum(u*v for u, v in zip(x, y))


def sub(x, y):
    return tuple(u-v for u, v in zip(x, y))


def det(a):
    if not a:
        return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in a[1:]])
               for j, x in enumerate(a[0]))


def volume2(points):
    vectors = [sub(x, points[0]) for x in points[1:]]
    return det([[dot(v, w) for w in vectors] for v in vectors])


def compositions(k, n):
    for cuts in combinations(range(1,n), k-1):
        yield tuple(b-a for a,b in zip((0,)+cuts,cuts+(n,)))


def test(points, weights, scale):
    # The cube has squared edge length scale. Any affinely independent
    # k-tuple of unscaled integer points has Gram determinant at least one.
    n, k = sum(weights), len(points)
    order = sorted(range(k), key=lambda i: -weights[i])
    x = [points[i] for i in order]
    w = [weights[i] for i in order]
    v = [volume2(x[:i+1]) for i in range(k)]
    assert all(d >= 1 for d in v)
    r = F(w[0], n)
    u = sum(F(a,n)**2 for a in w)
    lhs = F(1)
    steps = F(1)
    loss = F(1)
    for i in range(1,k):
        d2 = scale*F(v[i], v[i-1])
        ratio = F(sum(w[:i+1]), sum(w[:i]))
        lhs *= d2**w[i]
        loss *= ratio**w[i]
        steps *= (d2/ratio)**w[i]
    assert lhs >= scale**(n-w[0])
    assert loss <= (u/(r*r))**w[0]
    center = tuple(F(sum(a*b for a,b in zip(w,col)),n) for col in zip(*x))
    variance = scale*sum(F(a,n)*dot(sub(z,center),sub(z,center))
                         for a,z in zip(w,x))
    assert (variance/(1-r))**(n-w[0]) >= steps
    for lam in [F(1), F(5,3), F(2)]:
        q = 2*variance+lam*u
        assert q**n >= (2*scale)**(n-w[0])*(lam*r)**w[0]


tested = degenerate = examples = 0
cube = list(product(range(2), repeat=3))
for k in range(2,5):
    for pts in combinations(cube,k):
        if volume2(pts) == 0:
            degenerate += 1
            continue
        examples += 1
        for z in compositions(k,8):
            for s in (F(1), F(9,16)):
                test(pts,z,s)
                tested += 1
assert degenerate and examples and tested
print("Independent supports, excluded dependent supports:", examples, degenerate)
print("Sorted tests, final weighted bounds:", tested, 3*tested)
print("PASS")
