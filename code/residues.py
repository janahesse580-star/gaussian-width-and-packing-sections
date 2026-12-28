"""An exact three-level Euclidean example with arbitrary real heights."""
from fractions import Fraction as F
from math import gcd, lcm
from itertools import combinations
if not __debug__:
    raise SystemExit("Run with assertions enabled.")

M, scale, gaps = 99, 30, 3
mods = (7, 9, 11)


def need(x, y):
    assert x != y
    for j, k in enumerate(reversed(mods)):
        if (x-y) % k == 0:
            return j
    return gaps


def graph(states, compatible):
    adj = [0]*len(states)
    for i,j in combinations(range(len(states)), 2):
        if compatible(states[i],states[j]):
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return adj


def contains_clique(adj, available, size):
    # Partition available vertices into independent color classes.
    # Search cliques by the last vertex in that order. At each step
    # the color of this last vertex bounds the clique cardinality.
    if size <= 0:
        return True
    if available.bit_count() < size:
        return False
    classes = 0
    remaining = available
    order = []
    while remaining:
        classes += 1
        pool = remaining
        while pool:
            v = pool & -pool
            i = v.bit_length()-1
            remaining ^= v
            pool ^= v
            pool &= ~adj[i]
            order.append((v, i, classes))
    for v,i,upper in reversed(order):
        if upper < size:
            return False
        available ^= v
        if contains_clique(adj, available & adj[i], size-1):
            return True
    return False


def exact(adj, target):
    mask = (1 << len(adj))-1
    assert contains_clique(adj, mask, target)
    assert not contains_clique(adj, mask, target+1)


# Squared distance for a distinct pair requiring gap g/scale is
# (scale^2-g^2)/(scale^2-gaps^2). Centering gives Euclidean points.
assert (M-1)*F(gaps**2,scale**2-gaps**2) < 1
for i,j in combinations(mods,2):
    assert gcd(i,j) == 1
    bins = {}
    for x in range(M):
        key = (x % i, x % j)
        bins[key] = bins.get(key,0)+1
    assert max(bins.values()) == (M+lcm(i,j)-1)//lcm(i,j)
for j,k in enumerate(mods):
    a = (M+k-1)//k
    exact(graph(range(M), lambda x,y: need(x,y) <= gaps-j-1),a)
    assert (M+a-1)//a == k
    print("Threshold",j+1,"independence number",a,"colors",k)

# Shift a half-open interval to [0,3) in units of 1/30. Flooring the
# rescaled heights preserves every integer gap, and no label repeats.
states = [(x,i) for x in range(M) for i in range(gaps)]


def adjacent(u, v):
    x, i = u
    y, j = v
    return x != y and abs(i-j) >= need(x,y)


exact(graph(states,adjacent), M//mods[-1])
assert M % mods[-1] == 0
period = F(gaps*mods[-1],scale)
assert period >= 1
for x,y in combinations(range(M),2):
    z = abs(x % mods[-1] - y % mods[-1])
    assert gaps*min(z,mods[-1]-z) >= need(x,y)
print("Width 1/10, maximum points", M//mods[-1])
print("Color integral",F(sum(mods),scale),"minimum period",period)
print("PASS")
