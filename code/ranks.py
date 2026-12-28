"""Exact finite checks for distance ranks and exponential-clock sampling.

This does not approximate any limiting Gaussian free energy. Dyadic Gibbs
weights amount to fixing a field and a temperature before taking expectations.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def norm2(a):
    return sum(x*x for x in a)


def dist(a, b):
    return sum((x-y)**2 for x, y in zip(a, b))


def centers(points):
    # A minimum enclosing disk in the plane has at most three supports.
    yield from points
    for a, b in combinations(points, 2):
        yield tuple(Q(x+y, 2) for x, y in zip(a, b))
    for a, b, c in combinations(points, 3):
        x1, y1 = (2*(x-y) for x, y in zip(b, a))
        x2, y2 = (2*(x-y) for x, y in zip(c, a))
        d = x1*y2-x2*y1
        if d:
            u, v = norm2(b)-norm2(a), norm2(c)-norm2(a)
            yield Q(u*y2-v*y1, d), Q(x1*v-x2*u, d)


def minimum_disks(S):
    rows = [sorted(dist(x, m) for x in S) for m in set(centers(S))]
    radii = [min(column) for column in zip(*rows)]
    assert radii[0] == 0 and all(v >= Q(1, 4) for v in radii[1:])
    return radii


def rank_test(S, V, a, b):
    wt = [Q(2)**(a*x+b*y) for x, y in S]
    Z = sum(wt)
    m = tuple(sum(z*x for z, x in zip(wt, col))/Z for col in zip(*S))
    r = [dist(x, m) for x in S]
    k = [sum(d <= c for d in r) for c in r]
    assert all(V[j-1] <= d for j, d in zip(k, r))
    for t in range(1, len(S)+2):
        # All points tied at the cutoff use the LAST rank.
        assert sum(j < t for j in k) < t
        for cap in (min(wt), Z/len(wt), max(wt)):
            mass = sum(z for z, j in zip(wt, k) if j < t and z <= cap)
            assert mass <= (t-1)*cap
    # Barycenter identity by independent draws, allowing ties.
    lhs = sum(z*d for z, d in zip(wt, r))*Z
    rhs = sum(wt[i]*wt[j]*dist(S[i], S[j]) for i, j in combinations(range(len(S)), 2))
    assert lhs == rhs
    return len(set(r)) < len(S)


grid = list(product((-1, 0, 1), repeat=2))
groups = laws = with_ties = 0
for N in range(1, len(grid)+1):
    for S in combinations(grid, N):
        groups += 1
        V = minimum_disks(S)
        for a, b in ((0, 0), (0, 1), (1, 1), (1, -2), (3, 2)):
            laws += 1
            with_ties += rank_test(S, V, a, b)
assert (groups, laws) == (511, 2555) and with_ties > 0
print("Point sets, Gibbs laws, laws with a tied distance:", groups, laws, with_ties)


def sample(g, w):
    n = len(w)
    rows = [sum(w[j] for j in g[i]) for i in range(n)]
    expectation = [Q(0)]*n
    order_mass = square = Q(0)
    for ord_ in permutations(range(n)):
        left = sum(w)
        prob = Q(1)
        for v in ord_:
            prob *= Q(w[v], left)
            left -= w[v]
        order_mass += prob
        # Keep strict local minima of the arrival times. The first earlier
        # neighbor need not itself survive.
        keep = [i for j, i in enumerate(ord_) if g[i].isdisjoint(ord_[:j])]
        assert all(j not in g[i] for i, j in combinations(keep, 2))
        for i in keep:
            expectation[i] += prob*rows[i]
            square += prob*rows[i]**2
    assert order_mass == 1 and expectation == list(w)
    assert square == sum(w[i]*w[j] for i in range(n) for j in g[i])


graphs = runs = 0
for n in range(1, 6):
    pairs = list(combinations(range(n), 2))
    for bits in range(2**len(pairs)):
        g = [{i} for i in range(n)]
        for k, (a, b) in enumerate(pairs):
            if bits >> k & 1:
                g[a].add(b)
                g[b].add(a)
        graphs += 1
        for w in ((1,)*n, (2, 5, 1, 11, 3)[:n]):
            sample(g, w)
            runs += 1
assert graphs == 1099 and runs == 2198
print("Conflict graphs, clock laws:", graphs, runs)
print("PASS")
