"""Small exact examples for Counting and stability for finite spectra of flat tori.

Use Python 3.10 or later, without optimization. No files are created. The
proofs are in the papers. This program checks arithmetic and examples.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, isqrt, prod
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit("Please run without -O or -OO.")

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def hnf(n, t):
    """Index-t superlattices, by the final pivot of a dual triangular basis."""
    if n == 1:
        return 1
    return sum(j ** (n - 1) * hnf(n - 1, t // j)
               for j in range(1, t + 1) if t % j == 0)


def counts(n, s):
    """Ordered tuples, weighted codes, and the grid denominator in rank n."""
    d = n * (n + 1) // 2
    assert 2 <= n <= s <= d
    A = B = 0
    for t in range(1, factorial(n) + 1):
        if t < factorial(n):
            b = ((2*t + 1)*3**(n-1) - 2*n - 1) // 2
            A += hnf(n, t) * comb(s, n) * prod(b - j for j in range(s-n))
        B += (1 + s*(s+1))**d * hnf(n, t) * t**(n+1)
    M = 16 * d**2 * n**d * factorial(n)**(n+1)
    # Scaled determinants, the correction, and preservation of minimal vectors.
    assert (1 + F(1, d))**d < 3
    assert 3*d*(M // (16*d*d))*5*d < M-1
    assert (F(5*d + 1, 5*d - 1))**2 < 1 + F(1, d)
    return A, B, M


def independent(rows):
    """Exact row independence test on small rational matrices."""
    a = [list(map(F, row)) for row in rows]
    k = 0
    for j in range(len(a[0])):
        piv = next((i for i in range(k, len(a)) if a[i][j]), None)
        if piv is None:
            continue
        a[piv], a[k] = a[k], a[piv]
        for r in range(k+1, len(a)):
            q = a[r][j] / a[k][j]
            a[r] = [x-q*y for x, y in zip(a[r], a[k])]
        k += 1
    return k == len(rows)


def tied_records():
    """Different ten-row greedy records at the same twelve-pair D4 tie."""
    # Work in the even-sum sublattice of Z^4 with the Euclidean norm.
    # There is no norm 1. The twelve pairs of norm 2 come in three groups.
    groups = []
    for partition in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        vv = []
        for i, j in partition:
            for sign in (-1, 1):
                vv.append(tuple(int(i == k)+sign*int(j == k) for k in range(4)))
        groups.append(vv)
    vectors = sum(groups, [])
    short = {v for v in product((-1, 0, 1), repeat=4)
             if sum(v) % 2 == 0 and 0 < sum(x*x for x in v) <= 2
             and next(x for x in v if x) > 0}
    assert len(short) == 12 and set(vectors) == short
    rows = [tuple(v[i]*v[j] for i in range(4) for j in range(i, 4)) for v in vectors]
    a, b, c = [0, 2, 4, 6], [1, 3, 5, 7], [0, 8, 9, 10]
    codes, orders = [], []
    for weights in (a+b+c, b+a+c):
        assert sorted(weights) == [0, 0] + list(range(1, 11))
        order = tuple(weights.index(k) for k in range(10, 0, -1))
        record = [rows[i] for i in order]
        assert independent(record)
        # Each greedy prefix costs 2 per row, already from the last tie at m=1.
        code = tuple(sum((10-i)*x for i, x in enumerate(column))
                     for column in zip(*record))
        orders.append(order)
        codes.append(code)
    assert orders[0] != orders[1] and codes[0] == codes[1]
    print("Two different greedy records of rank 10 share S:", codes[0])


def binary(a, b, u):
    return F(a), F(b), F(u)


def value(g, x, y):
    a, b, u = g
    return a*x*x + b*y*y + 2*u*x*y


def determinant(g):
    a, b, u = g
    return a*b-u*u


def ellipsoid(g, cap):
    """All sign pairs through the cap including equalities."""
    a, b, _ = g
    det = determinant(g)
    assert a > 0 and det > 0
    i = isqrt(int(cap*b/det))
    j = isqrt(int(cap*a/det))
    return sorted((value(g, x, y), (x, y))
                  for x in range(i+1) for y in range(-j, j+1)
                  if (x, y) > (0, 0) and value(g, x, y) <= cap)


def binary_error(g, h):
    """Minimize entry error under unimodular changes of the rival g."""
    a, b, u = h
    best = max(abs(x-y) for x, y in zip(g, h))
    ev = ellipsoid(g, max(a, b) + best)
    for (p, (i, j)), (q, (k, l)) in product(ev, repeat=2):
        if abs(i*l - j*k) != 1:
            continue
        z = (value(g, i+k, j+l)-p-q)/2
        best = min(best, max(abs(p-a), abs(q-b), abs(abs(z)-abs(u))))
    return best


def residual(g, h, m):
    def prefix(f):
        cap = (m*m)*min(f[:2])
        # A smaller cap can save work in a narrow lattice.
        rows = ellipsoid(f, min(cap, max(f[:2]) + 2))
        if len(rows) < m:
            rows = ellipsoid(f, cap)
        assert len(rows) >= m
        return [x for x, _ in rows[:m]]
    return max(abs(x-y) for x, y in zip(prefix(g), prefix(h)))


def rectangle():
    # At the twelfth pair the target list ends inside a tie at 101.
    e = F(1, 2*counts(2, 3)[2])
    h = binary(1, 100, 0)
    g = binary(1+e/100, 100+e, F(201, 200)*e)
    m = 12
    tgt, got = ellipsoid(h, 102), ellipsoid(g, 102)
    assert len(tgt) == len(got) == 13 and tgt[-2][0] == tgt[-1][0] == 101
    assert residual(g, h, m) == e and binary_error(g, h) == F(201, 200)*e
    # The ordered rows used by g stay admissible as we correct it to h.
    assert [value(h, *v) for _, v in got] == [x for x, _ in tgt]
    assert got[0][0] == g[0] and got[11][0] == 101-e
    # The frame for the exact reference is the standard basis here.
    # Confirm the descending identity for all rows with |x|>1 in these lists.
    for _, (x, y) in got:
        if x <= 1:
            continue
        for f in (g, h):
            q = value(f, x, y)
            r, s = value(f, x-1, y), value(f, x-2, y)
            assert max(r, s, f[0]) < q and 2*r+2*f[0]-s == q
    print("Rectangle: 12 pairs, residual", e, "and optimal ratio 201/200")


def volume():
    unit, hexa = binary(1, 1, 0), binary(1, 1, F(1, 2))
    for j in (20, 100, 1000):
        t = F(1, j)
        a, u = (1+t*t)/(1-t*t), 2*t/(1-t*t)
        sq = binary(a, a, u)
        assert determinant(sq) == 1
        e = residual(sq, unit, 2)
        assert e == a-1 and binary_error(sq, unit)**2 == 2*e+e*e
        # Hexagonal first value. The trace-tangent witness is (-1,2,1).
        x = F(1, 2)+t
        hx = binary(1-t, (F(3, 4)+x*x)/(1-t), x)
        assert determinant(hx) == F(3, 4) and residual(hx, hexa, 1) == t
        assert 2-5*t <= binary_error(hx, hexa)/t <= 2+5*t
        # Near the other endpoint the first k of a tied pair matters.
        a, height = t/9, 9/t
        g = binary(a, height+a/4, a/2)
        assert determinant(g) == 1
        for m in (3, 4):
            assert residual(g, unit, m) == 2-t
        # Every basis includes a vector with |y|>=1, of cost at least g[1].
        assert g[1]-1 == 9/t-1+t/36 and 4*height > g[1]
    print("Fixed volume: square, hexagon and last-tie witnesses passed")


def main():
    for n in range(2, 6):
        d = n*(n+1)//2
        a, b, m = counts(n, d)
        print(f"n={n}: A={a} B={b} M={m}")
    assert counts(2, 3) == (6, 13**3 * 25, 9216)
    tied_records()
    rectangle()
    volume()
    for name in ("local.py", "witnesses.py", "long.py"):
        runpy.run_path(str(HERE / name), run_name="__main__")
    print("All examples passed.")


if __name__ == "__main__":
    main()
