"""One-dimensional conditional mixtures. Exact tests of both comparisons."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def square(x):
    return x*x


def triangular(x):
    # CDF of the difference of independent uniforms on [0,1].
    if x <= -1:
        return F(0)
    if x <= 0:
        return square(x+1)/2
    if x <= 1:
        return 1-square(1-x)/2
    return F(1)


@lru_cache(None)
def probability(cells, r):
    # Each mass is spread uniformly over its own interval [i,i+1].
    return sum(a*b*(triangular(r-i+j)-triangular(-r-i+j))
               for i, a in enumerate(cells) for j, b in enumerate(cells))


def check(a, b, w):
    da, db = sum(map(square, a)), sum(map(square, b))
    d = w*da+(1-w)*db
    radius = 1/(2*d)
    skipped = 0
    for theta in (F(1, 8), F(1, 2), F(7, 8), F(99, 100)):
        cap = d/theta
        for f, norm in ((a, da), (b, db)):
            if norm > cap:
                skipped += 1
                continue
            h = tuple(min(x, cap/2) for x in f)
            mass = sum(h)
            assert mass >= 1-norm/(2*cap) >= F(1, 2)
            assert max(h)/mass <= cap and mass**2 >= 1-norm/cap
        for s in (F(1, 5), F(1, 2), F(1), F(7, 5), F(9, 5), F(2)):
            r = theta*radius*s
            p = w*probability(a, r)+(1-w)*probability(b, r)
            assert 0 <= p <= 1
            assert 1-p >= (1-theta)*(1-s/2)**2
            t = (r/radius)**2
            if t <= 2:
                assert p**2 <= t*(1-t/4)
    return skipped


lists = [tuple(F(i, 6) for i in v)
         for v in product(range(7), repeat=3) if sum(v) == 6]
cases = skipped = 0
for i, a in enumerate(lists):
    for b in lists[:i+1]:
        for w in (F(1, 5), F(1, 2), F(4, 5)):
            skipped += check(a, b, w)
            cases += 1
assert skipped > 0
print("Densities, mixture specifications, radii:", len(lists), cases, 24*cases)
print("Component-scale pairs using the trivial lower bound:", skipped)
print("PASS")
