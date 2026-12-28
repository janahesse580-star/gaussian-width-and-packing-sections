"""Exact rational checks of selected conditional bounds. Run with assertions enabled."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache

if not __debug__:
    raise SystemExit("Enable assertions")

scale = 10**32
eps = F(1, scale)


def floor32(x):
    return F((x * scale) // 1, scale)


def sqrtlo(x):
    return F(isqrt((x * scale**2) // 1), scale)


@lru_cache(None)
def small(x):
    assert 1 <= x <= 2
    a = (x-1)/(x+1)
    assert 0 <= a <= F(1, 3)
    # ln x = 2 atanh(a). Error after degree 77 is below eps.
    assert 2*a**79/(79*(1-a*a)) < eps
    return floor32(2 * sum(a**j / j for j in range(1, 78, 2)))


@lru_cache(None)
def loglo(x):
    x = F(x)
    assert x > 0
    z = x.numerator.bit_length() - x.denominator.bit_length()
    y = x * F(2)**(-z)
    if y < 1:
        z -= 1
        y *= 2
    assert abs(z) < 40
    return small(y) + z*small(F(2)) + min(z, 0)*2*eps


def loghi(x):
    return -loglo(1/F(x))


def expbounds(x):
    x = F(x)
    assert 0 <= x <= 6
    if x == 0:
        return F(1), F(1)
    t = total = F(1)
    for i in range(1, 81):
        t *= x/i
        total += t
    assert 2*t*x/81 < eps
    return floor32(total), floor32(total)+2*eps


def radius(x):
    return (1+x*x)/4


@lru_cache(None)
def rate(x, upper=False):
    k = (x-1)**2/(4*x)
    log = loghi if upper else loglo
    return log(1+k)+k*log(1+1/k)


@lru_cache(None)
def area(x, upper=False):
    t = x**3/3 + 1/x - F(4, 3)
    assert x > 1 and t > 0
    log, rev = (loghi, loglo) if upper else (loglo, loghi)
    return (t*log((x+1)/(x-1))+(x*x-1)/3+F(8, 3)*log((x+1)/2)-2*rev(x))/4


def inverse_lower(h):
    lo, hi = F('1.001'), sqrtlo(F(3))+eps
    assert rate(lo, True) < h < rate(hi)
    for _ in range(27):
        x = (lo+hi)/2
        if rate(x, True) < h:
            lo = x
        else:
            assert rate(x) > h
            hi = x
    return lo, hi


B = F('.278238668')
assert rate(sqrtlo(3)+eps, True) < B
X = F(7, 4)
assert rate(X) > B
assert area(X, True) < radius(X)**2 * (X*X-1) / X**3 * loglo((X+1)/(X-1))


def row(g, b, low, high, beta, t, x):
    assert g >= 0 and b >= 1 and beta > 0 and t > 0
    # b is the geometric radius, t the Gaussian precision.
    m = 2*low-B-loghi(b)
    assert 0 < m <= low <= high < rate(sqrtlo(3))
    a, ap = inverse_lower(m)
    assert beta*radius(ap) < 2*sqrtlo(area(a))
    y, _ = inverse_lower(low)
    assert 1 < x < y
    first = area(y)-area(x, True)-(beta*radius(x))**2
    d1, d2 = expbounds(g)
    z = t*t+beta*beta-2*beta*t/d2
    assert z >= 0
    j = (1-t/(beta*d1))/2 - sqrtlo((b*b+1/(4*beta*beta))*z) - eps
    second = rate(x)+beta**2*radius(x)+j-(t*(1+b*b)-1-loglo(t))/2-g
    assert min(first, second) > 0
    return min(first, second)


# At g=0, beta=t=1, retain just W and take the endpoints by concavity.
L0 = F(".18432064")
m0 = 2*L0-B
assert 0 < m0 < L0 < rate(sqrtlo(3))
z0 = min(sqrtlo(area(inverse_lower(a)[0]))+2*(L0-a)
         for a in (L0, m0))-F(1, 2)
assert z0 > 0
ml, mh = inverse_lower(m0)
assert radius(ml)**2 > 4*area(mh, True)
print("zero-rate margin x 10^12, rounded down", z0*10**12//1)

for inputs in [
        ('.001', '.1985', '1.044', '.962', '1.00243209'),
        ('.00105', '.19885', '1.044', '.962', '1.00348'),
        ('.0153', '.245', '1.177', '.895', '1.01434739'),
        ('.03', '.272', '1.264', '.875', '1.01129327'),
        ('.0313', '.2741', '1.27', '.874', '1.01159802')]:
    g, h, beta, t, x = map(F, inputs)
    margin = row(g, F(1), h, h, beta, t, x)
    print("unit radius", *inputs, "minimum margin x 10^12, rounded down", margin*10**12//1)


# The radius here dominates exp(L / p0), so its bound is sufficient also
# for variable p >= p0, with the threshold radius reset in the proof.
for inputs in [
        ('2.1', '.27268', '.854', '1.278937'),
        ('2.2', '.26617', '.868', '1.258726'),
        ('2.5', '.25137', '.900', '1.212300'),
        ('3',   '.23586', '.931', '1.164215'),
        ('4',   '.21956', '.962', '1.112458')]:
    p0, L, t, x = map(F, inputs)
    assert p0 > 1
    b = expbounds(L/p0)[1]
    assert b > 1
    margin = row(F(0), b, L, L, t, t, x)
    print("power", *inputs, "minimum margin x 10^12, rounded down", margin*10**12//1)


def angle(z, upper=False):
    assert 0 < z < 4
    return -(loglo if upper else loghi)(z*(1-z/4))/2


def window(inputs):
    g, p, b, k, beta, t, x, j, left, right, u, c, final = map(F, inputs.split())
    assert 0 <= g < F(1, 50) and p > 1 and 1 < b and 0 < j < 2 < u < 4
    q, w = F(1, 10), F(9, 10)
    assert 0 < left < w and 0 < right < q
    gap = row(g, b, k+loglo(b), k+loghi(b), beta, t, x)
    r = left+j*right/b**2
    z = left+right*u
    assert 0 < z <= 1
    lam = (p-1)/2 if z < 1 else q*(u-2)/(u*(4-u)*right)
    assert 0 <= lam <= (p-1)/2
    slope = q*(1/u-1/(4-u))/2+lam*right/z
    loss = w*k+q*angle(j, True)
    cost = (w*loghi(w/left)+q*loghi(q/right))/2
    assert F('1.8') < 2*c/q < 6
    last = w*g+q*loghi(4*(1-1/expbounds(2*c/q)[1]))/2
    margins = [gap, 1-b*b*r, (p-1)*loglo(b)-k, c-k+loglo(r)/2,
               -lam*(loghi(z)+(r-z)/z)-k,
               q*angle(u)-lam*loghi(z)-4*abs(slope)-loss, c-loss-cost, final-last]
    assert min(margins) > 0
    print("window", inputs, "minimum margin x 10^12, rounded down", min(margins)*10**12//1)


window("0 4 1.0735994 .15955269 .93853763 .93853763 1.14939822 1.828408 .81472540573 .03332639524 3.27901517 .243704 .06893115")
window("0 64 1.0368642 .17093085 .98060533 .98060533 1.07366630 1.806487 .87854489502 .03071564274 3.94899823 .224186 .06874694")
window(".00105 4 1.0806264 .17276641 .97425169 .89531972 1.16266434 1.858159 .80521787467 .03213049109 3.26743278 .262589 .06999713")
window(".00105 512 1.037 .18576252 1.02411995 .94127917 1.07496245 1.8 .878704 .0304 3.99 .238003 .06982962")
print("PASS")
