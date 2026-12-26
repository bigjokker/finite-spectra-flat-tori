"""Small exact LP checker for the one-reference tangent problem.

Inputs are one rational positive matrix and a number of sign pairs. The
caller supplies the reference list separately if the exact inverse has
several classes. This utility checks local isolation, not completeness of
the supplied global list. The exhaustive enumeration is for small examples.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def neg(v):
    return tuple(-x for x in v)


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


@lru_cache(maxsize=30000)
def det(A):
    if not A:
        return 1
    if len(A) == 1:
        return A[0][0]
    return sum((-1)**j*x*det(tuple(r[:j]+r[j+1:] for r in A[1:]))
               for j, x in enumerate(A[0]) if x)


def cof(A, i, j):
    return (-1)**(i+j)*det(tuple(r[:j]+r[j+1:] for k, r in enumerate(A) if k != i))


def bilinear_row(u, v):
    n = len(u)
    return (tuple(x*y for x, y in zip(u, v)) +
            tuple(u[i]*v[j]+v[i]*u[j] for i, j in combinations(range(n), 2)))


def flatten(g):
    return (tuple(g[i][i] for i in range(len(g))) +
            tuple(g[i][j] for i, j in combinations(range(len(g)), 2)))


def generate(g, m):
    """Enumerate all relevant signs, full last shell, and all integral isometries."""
    g = tuple(tuple(map(F, row)) for row in g)
    n = len(g)
    assert m > 0 and n > 0 and tuple(zip(*g)) == g
    assert all(det(tuple(r[:i] for r in g[:i])) > 0 for i in range(1, n+1))
    coeff = flatten(g)
    diag = [g[i][i] for i in range(n)]
    cap = max(m*m*min(diag), max(diag))
    k = [isqrt(int(cap*cof(g, i, i)/det(g))) for i in range(n)]
    pool = {}
    for v in product(*(range(-a, a+1) for a in k)):
        if any(v):
            val = dot(bilinear_row(v, v), coeff)
            if val <= cap:
                pool[v] = val
    pairs = sorted((t, v) for v, t in pool.items() if v > neg(v))
    tau = pairs[m-1][0]
    full = [v for t, v in pairs if t < tau]
    final = [v for t, v in pairs if t == tau]
    gauges = set()
    maps = 0
    for cols in product(*([v for v in pool if pool[v] == a] for a in diag)):
        if abs(det(cols)) != 1:
            continue
        rows = ([bilinear_row(x, x) for x in cols] +
                [bilinear_row(cols[i], cols[j]) for i, j in combinations(range(n), 2)])
        if tuple(dot(x, coeff) for x in rows) != coeff:
            continue
        gauges.add(tuple(sorted(set(rows + [neg(x) for x in rows]))))
        maps += 1
    assert gauges and maps
    return full, final, m-len(full), sorted(gauges), maps, tau


def recession(rows):
    """Return a nonzero recession direction if one exists."""
    n = len(rows[0])
    # Include the coordinate directions for rank-deficient lists. A pointed
    # nonzero cone has an extreme ray. Lineality contains such a nullvector
    # after intersecting it with appropriate coordinate hyperplanes.
    eye = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    pool = sorted(set(max(v, neg(v)) for v in rows + eye))
    for block in combinations(pool, n-1):
        x = tuple((-1)**j*det(tuple(r[:j]+r[j+1:] for r in block)) for j in range(n))
        if any(x):
            for y in (x, neg(x)):
                if all(dot(v, y) <= 0 for v in rows):
                    return y
    return None


def vertices(cons):
    """Generate vertices of integer inequalities a.x<=b, grouping parallel slabs."""
    directions = {}
    for v, b in cons:
        w = max(v, neg(v))
        directions.setdefault(w, set()).add(b if v == w else -b)
    n = len(cons[0][0])
    for mat in combinations(directions, n):
        div = det(mat)
        if not div:
            continue
        adj = tuple(tuple(cof(mat, j, i) for j in range(n)) for i in range(n))
        if div < 0:
            div = -div
            adj = tuple(map(neg, adj))
        for rhs in product(*(sorted(directions[v]) for v in mat)):
            x = tuple(dot(r, rhs) for r in adj)
            if all(dot(v, x) <= b*div for v, b in cons):
                yield tuple(F(t, div) for t in x)


def quotient(direct, gauges, cons):
    if len(gauges) == 1:
        return direct
    optimum = None
    # Hypograph of the minimum after selecting one signed entry per gauge.
    # A vertex attaining the maximum exists because the base is bounded.
    base = [(v+(0,), b) for v, b in cons]
    choices = {tuple(sorted(set(fs))) for fs in product(*gauges)}
    for chosen in sorted(choices):
        pts = vertices(base+[(neg(v)+(1,), 0) for v in chosen])
        for pt in pts:
            if optimum is None or pt[-1] > optimum[0]:
                optimum = pt[-1], pt[:-1]
    assert optimum
    return optimum


def compute(g, m):
    A, B, r, gauges, maps, tau = generate(g, m)
    base = [row for v in A for row in (bilinear_row(v, v), neg(bilinear_row(v, v)))]
    last = [bilinear_row(v, v) for v in B]
    out = dict(sign_pairs=m, through=str(tau), A=A, B=B, r=r, automorphisms=maps,
               distinct_entry_norms=len(gauges), branches=[])
    for chosen in combinations(range(len(B)), r):
        rows = base + list(map(neg, last)) + [last[i] for i in chosen]
        ray = recession(rows)
        if ray is not None:
            out.update(unbounded=True, exact_ray=ray, chosen=chosen)
            return out
        cons = [(row, 1) for row in rows]
        raw = max((max(map(abs, h)), h) for h in vertices(cons))
        value, h = quotient(raw, gauges, cons)
        assert value == min(max(dot(x, h) for x in gauge) for gauge in gauges)
        lower = [abs(dot(bilinear_row(v, v), h)) for v in A]
        tail = sorted(dot(w, h) for w in last)
        assert max(lower+[abs(tail[0]), abs(tail[r-1])]) == 1
        out["branches"].append(dict(chosen=chosen, fixed=str(raw[0]), optimal=str(value),
                                    direction=list(map(str, h))))
    out.update(unbounded=False,
               fixed=str(max(F(b["fixed"]) for b in out["branches"])),
               optimal=str(max(F(b["optimal"]) for b in out["branches"])))
    return out


def tri(p, q, r):
    return ((1, p, q), (p, 1, r), (q, r, 1))


def tests():
    square = ((1, 0), (0, 1))
    hexagonal = ((1, F(1, 2)), (F(1, 2), 1))
    return [
        ("rank_one", ((F(7, 11),),), 5, "1/25"),
        ("square_missing", square, 2, None),
        ("square_partial", square, 3, "3/2"),
        ("square_complete", square, 4, "1"),
        ("rectangle", ((1, 0), (0, 100)), 12, "201/200"),
        ("hexagonal", hexagonal, 3, "1"),
        ("cubic_first_of_six", tri(0, 0, 0), 4, "3/2"),
        ("ternary_plus", tri(*([F(1, 8)]*3)), 9, "1"),
        ("ternary_minus", tri(*([-F(1, 8)]*3)), 9, "3/2"),
        ("continuous_endpoint", tri(0, F(1, 10), F(1, 5)), 9, "3/2"),
        ("continuous_regular", tri(F(1, 200), F(1901, 20000), F(1, 5)), 9, "1"),
    ]


def main():
    for key, g, m, expected in tests():
        case = compute(g, m)
        assert case.get("optimal") == expected and case["unbounded"] == (expected is None)
        if key == "hexagonal":
            assert case["fixed"] == "3/2" and case["automorphisms"] == 12
        print(key, len(case["branches"]), case["automorphisms"],
              case.get("fixed"), case.get("optimal"), flush=True)
    print('Local multipliers passed:', len(tests()))


if __name__ == '__main__':
    main()
