"""Independent checks of the projection and cylinder estimates."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, comb
from decimal import Decimal as D, getcontext

if not __debug__:
    raise SystemExit("Run with assertions enabled")


def lower_exp_minus(x):
    assert 0 <= x < 1
    return sum((-x)**j/factorial(j) for j in range(8))


C = Q(13, 20)
e_lo = sum(Q(1, factorial(i)) for i in range(8))
a_hi = C / (2*e_lo)
# x^2/(x-1) is increasing for x>=2. Test intervals, not isolated samples.
bounds = [C*x*x/(2*(x-1))*lower_exp_minus(a_hi*(x+Q(1, 100)))
          for x in (Q(j, 100) for j in range(200, 500))]
bounds.append(Q(32, 25)*lower_exp_minus(Q(16, 25)/e_lo))
assert min(bounds) > Q(501, 500)
assert Q(57, 100)**2 < C/2 and Q(1, 999) < Q(1, 500)
print("rational lower bound x 10^7 rounded down", min(bounds)*10**7//1)


def quadratic(p):
    # The coordinates are -1,0,1 in units of 1/sqrt(3).
    return (sum(p[i]*p[j]*(i-j)**2 for i, j in product(range(3), repeat=2))
            + 5*sum(x*x for x in p))/3


for k in range(1, 4):
    for s in combinations(range(3), k):
        assert quadratic([Q(int(i in s), k) for i in range(3)]) >= 1
p = [Q(3, 10), Q(2, 5), Q(3, 10)]
assert quadratic(p) == Q(29, 30)
print("nonuniform witness", quadratic(p))
for h in range(2, 8):
    mean = 0
    for a in range(h+1):
        for b in range(h-a+1):
            c = h-a-b
            weight = comb(h, a)*comb(h-a, b)*p[0]**a*p[1]**b*p[2]**c
            mean += weight*quadratic([Q(x, h) for x in (a,b,c)])
    assert mean*h == (h-1)*quadratic(p)+Q(5, 3)
print("exact empirical laws", 6)


# The pi factors cancel. Use the recurrence for the ratio V(u+m)/V(u)
# with even m to avoid gamma evaluation or asymptotic Stirling formulas.
getcontext().prec = 68


def log_ratio(u, m):
    return -sum((u/2+i).ln() for i in range(1, m//2+1))


def A(s):
    h = s/(s-1)
    return (s.ln()/s-h.ln()/h)/2


def check(n, m):
    x, y = D(n), D(m)
    q = y/(x+y)
    t = (x/(x+2*y)).sqrt()
    p = 1+t
    r = p/(2*t)
    k = 1-1/r
    F = ((1+q)*(1+q).ln()+(1-q)*(1-q).ln())/4
    z = (-log_ratio(x, m)+log_ratio(x*r, m)/r
         +k*(log_ratio(D(0), m)-y*D(2).ln()/2)+y*(2*A(p)+A(r)))
    assert z < -(x+y)*F
    return -z-(x+y)*F


samples = [check(n, m) for n in (1,2,3,10,65,127,2048,1000000)
           for m in (2,4,10,16,32,64,82,200,400)]
print("even codimensions", len(samples), "smallest log slack %.9g" % min(samples))
print("PASS")
