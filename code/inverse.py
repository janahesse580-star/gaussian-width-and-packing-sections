"""Exact finite tests for inversion of one Matérn II thinning.
Only the Python standard library is needed. No simulated Poisson samples.
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def positive_definite(a):
    # Recursive Schur complements of a symmetric matrix.
    while a:
        if a[0][0] <= 0:
            return False
        a = [[x-y*z/a[0][0] for x, z in zip(row[1:], a[0][1:])]
             for row, y in ((r, r[0]) for r in a[1:])]
    return True


def solve_one(a):
    # Solve A w = 1 by row reduction. A need not be symmetric.
    b = [row+[F(1)] for row in a]
    for j in range(len(b)):
        i = next((i for i in range(j, len(b)) if b[i][j]), None)
        if i is None:
            return None
        b[i], b[j] = b[j], b[i]
        b[j] = [x/b[j][j] for x in b[j]]
        for i in range(len(b)):
            if i != j:
                b[i] = [x-b[i][j]*y for x, y in zip(b[i], b[j])]
    return [row[-1] for row in b]


def multiply(a, x):
    return [sum(u*v for u, v in zip(row, x)) for row in a]


def check(k, mu):
    # T = K diag(mu) on L^2(mu). Norm below 1 iff diag(mu)(I-T)
    # is positive definite, by symmetry in that space and entrywise signs.
    n = len(mu)
    t = [[mu[j]*k[i][j] for j in range(n)] for i in range(n)]
    a = [[int(i == j)-t[i][j] for j in range(n)] for i in range(n)]
    good = positive_definite([[mu[i]*x for x in a[i]] for i in range(n)])
    w = solve_one(a)
    assert good == (w is not None and min(w) >= 1)
    if good:
        assert multiply(t, w) == [x-1 for x in w]
    return good, max(map(sum, t)) >= 1, w


def exhaustive():
    graphs = total = accepted = exceptional = 0
    for n in range(1, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            k = [[int(i == j) for j in range(n)] for i in range(n)]
            for bit, (i, j) in enumerate(pairs):
                k[i][j] = k[j][i] = (mask >> bit) & 1
            graphs += 1
            for mu in ([F(2, 5)]*n, [F(1, j+2) for j in range(n)],
                       [F(j+1, 12) for j in range(n)]):
                good, large, _ = check(k, mu)
                total += 1
                accepted += good
                exceptional += good and large
    assert graphs == 1099 and 0 < exceptional < accepted < total
    print("Graphs, profiles, accepted, accepted with max row >= 1:",
          graphs, total, accepted, exceptional)


def exp_interval(x):
    # e^x for 0 < x < 5 by the first 61 terms and a geometric tail.
    assert 0 < x < 5
    lo = sum(x**i/factorial(i) for i in range(61))
    return lo, lo + x**61/factorial(61)/(1-x/62)


def intervals():
    k = [[1,1,0], [1,1,1], [0,1,1]]
    mu = [F(2,5)]*3
    assert check(k,mu) == (True,True,[25,35,25])
    assert not check(k,[F(9,20)]*3)[0]
    # Rank-three action on constants over three disjoint intervals.
    # Radii 1/20, center spacing 3/4. Diagonal blocks are all ones.
    assert F(3,4)+F(1,10) < 1 < F(3,2)-F(1,10)
    # The proposed sub- and supersolutions v are candidate/target ratios.
    mid = list(map(F, ["3.10569207408562378", "4.24881589718702900",
                        "3.10569207408562378"]))
    for sign in (-1, 1):
        v = [x + sign*F(y,10**16) for x, y in zip(mid,[25,35,25])]
        z = multiply(k,[x*y for x,y in zip(mu,v)])
        for vi, zi in zip(v,z):
            lo, hi = exp_interval(zi)
            # b(z) = z e^z/(e^z-1) decreases as a function of
            # the substituted exponential when z is kept fixed.
            if sign < 0:
                assert vi < zi*hi/(hi-1)
            else:
                assert vi > zi*lo/(lo-1)
    print("Three interval example: both rational barriers verified.")


if __name__ == "__main__":
    intervals()
    exhaustive()
    print("PASS")
