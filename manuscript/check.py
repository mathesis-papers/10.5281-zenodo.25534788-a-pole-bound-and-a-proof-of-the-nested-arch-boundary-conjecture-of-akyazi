"""Exact finite checks using (4.8)-(4.11) and (5.4) of arXiv:2611.26570v1."""
from fractions import Fraction as Q
from math import comb, factorial as fac, prod
from functools import lru_cache


@lru_cache(None)
def p(n, c):
    """Signed coefficient from (4.12), in factorial form with zero extension."""
    if c > n:
        return Q(0)
    cat = comb(2*c-2, c-1) // c
    return Q((-1)**c * (3*c-1) * cat * fac(2*n-c) * fac(n+c-1),
             fac(n-c) * fac(2*n+c-1))


def matrix(n, m=None):
    m = m or n
    @lru_cache(None)
    def H(c, d):
        return sum((p(w,c)*p(w-1,d) - p(w-1,c)*p(w,d)
                    for w in range(max(c,d), n+1)), Q(0))

    rows = []
    for r in range(m):
        rows.append({c: comb(c-1, 2*r+2-c) for c in range(r+2, 2*r+3)})
        rows.append({c: sum(comb(c,t) for t in range(2*r+3-c))
                     for c in range(1, 2*r+3)})
    u = [sum((v*p(n,c) for c,v in row.items()), Q(0)) for row in rows]

    def entry(i,j):
        r,s = i//2,j//2
        if i%2 and not j%2:
            return -entry(j,i)
        z = sum((v*w*H(c,d) for c,v in rows[i].items()
                 for d,w in rows[j].items()), Q(0))
        if i%2:
            return z + u[i] - u[j] - ((s>r)-(s<r))
        if j%2:
            return z + u[i] + (r==s)
        return z

    return [[entry(i,j) for j in range(2*m)] for i in range(2*m)]


def pf(a):
    """Eliminate a nonzero pair by skew Schur complementation."""
    if not a:
        return Q(1)
    j = next((j for j in range(1,len(a)) if a[0][j]), None)
    if j is None:
        return Q(0)
    order = [i for i in range(1,len(a)) if i != j]
    pivot = a[0][j]
    b = [[a[r][s] - (a[0][r]*a[j][s]-a[0][s]*a[j][r])/pivot
          for s in order] for r in order]
    return (-1)**(j-1) * pivot * pf(b)


for n in range(1,13):
    a = matrix(n)
    assert all(a[i][j] == -a[j][i] for i in range(2*n) for j in range(2*n))
    assert a[-2] == [0]*(2*n-1) + [1]
    full = pf(a)
    prefix = pf([r[:-2] for r in a[:-2]])
    assert full == prefix == prod(Q(fac(n+j),fac(3*j+1)) for j in range(n))
    print(f"k={n:2d}   Pf(full) = Pf(prefix) = 1/A_k = {full}")



def scaled(m, n):
    den = prod((4*n*n - (2*j+1)**2)**(m-j) for j in range(m))
    a = matrix(n, m)
    return den * pf(a)


def interpolate(samples):
    """Expand the Lagrange basis in ascending powers of t."""
    coeff = [Q(0)] * len(samples)
    for u, y in samples:
        term = [y]
        for v, _ in samples:
            if u != v:
                term = [(b-v*a)/(u-v) for a,b in zip(term+[0], [0]+term)]
        coeff = [a+b for a,b in zip(coeff,term)]
    return coeff


def evaluate(coeff, x):
    return sum(c*x**i for i,c in enumerate(coeff))


# Half-plane probabilities from Table 1 of arXiv:2611.26570v1.
limits = [Q(a,2**b) for a,b in [(3,3),(59,10),(7737,21),
                                (6803145,36),(40210542795,55)]]


for m in range(1, 6):
    degree = m*(m+1)//2
    points = [(n*n, scaled(m, n)) for n in range(m, m+degree+1)]
    coeff = interpolate(points)
    assert coeff[-1] == 4**degree * limits[m-1] > 0
    assert all(c.denominator & (c.denominator-1) == 0 for c in coeff)
    assert all(evaluate(coeff, Q((2*j+1)**2,4)) for j in range(m))
    if m == 2:
        assert coeff == [Q(a,16) for a in (576,866,299,59)]
        print("Values of S_2 at 4, 9, 16, 25:", [str(y) for _,y in points])
    for x,y in points:
        assert evaluate(coeff,x) == y
    for n in range(m+degree+1, m+degree+4):
        assert scaled(m, n) == evaluate(coeff, n*n)
    print(f"m={m}   degree {degree}, dyadic coefficients, leading term matches Table 1,"
          " all poles attained, three further sizes agree")

