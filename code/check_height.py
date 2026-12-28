"""Test weighted circular colorings independently by finite enumeration.
For integer weights an optimum in the continuum could a priori be smaller.
The lower bound in the paper applies to arbitrary real heights.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from itertools import combinations,product
from fractions import Fraction as Q

def required(a,b):
    return 0 if a[0]==b[0] else 1 if a[1]==b[1] else 2


def valid(h,x,i,values):
    for j in range(i):
        d=abs(x[i]-x[j])
        if min(d,h-d)<required(values[i],values[j]):
            return False
    return True


def count(h,values):
    def extend(x):
        if len(x)==len(values):
            return 1
        return sum(extend(x+[t]) for t in range(h) if valid(h,x+[t],len(x),values))
    return extend([0])


for m,k in [(3,2),(4,2),(4,3)]:
    # Example with gaps in units 1/10. Check negative definiteness via
    # Gram bounds on row and column subspaces, then the combinatorial core.
    r2=Q(100,96)
    s2=Q(99,96)
    A,B=r2-1,s2-1
    assert max(k*A,m*B)<1+A+B
    V=list(product(range(m),range(k)))
    for i,j in combinations(V,2):
        D=r2 if i[0]==j[0] else s2 if i[1]==j[1] else Q(1)
        assert 1-D/r2==Q(required(i,j)**2,100)
    # Only the weighted graph circle is tested here. The periodic height
    # problem has the extra constraint of at least ten units per orbit.
    vals=[count(h,V) for h in range(1,2*m+1)]
    assert not any(vals[:-1]) and vals[-1]
    print(m,k,'solutions with the first label at zero',vals)
    # Max number of points in a half-open strip of width two:
    # classes at heights 0 and 1 must respect the gap weights.
    def strip(i,A,B):
        if i==len(V):
            return len(A)+len(B)
        best=strip(i+1,A,B)
        for first,second in [(A,B),(B,A)]:
            if all(required(v,V[i])==0 for v in first) and all(required(v,V[i])<2 for v in second):
                best=max(best,strip(i+1,first+[V[i]],second))
        return best
    assert strip(0,[],[])==k
print('Strip bounds checked')
