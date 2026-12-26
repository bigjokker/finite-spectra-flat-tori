"""Exact witness verification on full convex parameter cells, ranks 2 and 3.

All input matrices, thresholds and proposed errors are interpolated affinely
from the displayed vertices. Check common signed equalities, inequalities
and all potentially improving unimodular maps on each whole cell.
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def binary(a, b, u):
    return ((F(a), F(u)), (F(u), F(b)))


def ternary(p, q, r, x=0, y=0, z=0):
    return tuple(tuple(map(F, row)) for row in (
        (1+x, p, q), (p, 1+y, r), (q, r, 1+z)))


def eigen_bound(g):
    return min(row[i] - sum(abs(x) for j, x in enumerate(row) if i != j)
               for i, row in enumerate(g))


def dot(g, x, y):
    return sum(g[i][j] * xi * yj for i, xi in enumerate(x)
               for j, yj in enumerate(y) if xi and yj)


def det(cols):
    if len(cols) == 2:
        a, b = cols
        return a[0]*b[1] - a[1]*b[0]
    a, b, c = cols
    return sum(a[i]*(b[(i+1) % 3]*c[(i+2) % 3] -
                     b[(i+2) % 3]*c[(i+1) % 3]) for i in range(3))


def box(gap, limit, n):
    # gap times Euclidean squared norm bounds every value from below.
    assert gap > 0
    k = 0
    while gap*(k+1)**2 <= limit:
        k += 1
    return [v for v in product(range(-k, k+1), repeat=n)
            if 0 < gap*sum(i*i for i in v) <= limit]


def order(gs, m, cap):
    vv = [v for v in box(min(map(eigen_bound, gs)), cap, len(gs[0]))
          if next(i for i in v if i) > 0]
    vals = {v: tuple(dot(g, v, v) for g in gs) for v in vv}
    # Sorting at the common barycenter. Verify this exact choice everywhere.
    cut = sorted(vv, key=lambda v: sum(vals[v]))[:m]
    assert len(cut) == m
    for j in range(len(gs)):
        a = [vals[v][j] for v in cut]
        assert a == sorted(a) and a[-1] <= cap
        assert all(a[-1] <= vals[v][j] for v in vv if v not in cut)
    return cut, [vals[v] for v in cut]


def errors(gs, refs, expected):
    n = len(gs[0])
    checked = 0
    winners = []
    assert min(expected) >= 0
    for label, qs in enumerate(zip(*refs)):
        # A strict improvement anywhere has every column under its
        # diagonal cap there. Each such inequality must hold at some
        # vertex, which may be a different vertex for each column.
        pool = box(min(map(eigen_bound, gs)),
                   max(q[i][i]+b for q, b in zip(qs, expected) for i in range(n)), n)
        columns = [[v for v in pool if any(dot(g, v, v) <= q[i][i]+b
                    for q, g, b in zip(qs, gs, expected))] for i in range(n)]
        for cols in product(*columns):
            if abs(det(cols)) != 1:
                continue
            checked += 1
            rows = [tuple(dot(g, cols[i], cols[j])-q[i][j]
                          for g, q in zip(gs, qs))
                    for i in range(n) for j in range(i, n)]
            # A single signed entry certifies this lower bound everywhere.
            assert any(all(s*x >= b for x, b in zip(row, expected))
                       for s in (-1, 1) for row in rows), (cols, rows, expected)
            if all(all(abs(x) <= b for x, b in zip(row, expected)) for row in rows):
                winners.append((label, cols))
    assert winners
    return dict(unimodular_candidates=checked, common_best_maps=len(winners),
                one_map=winners[0])


def check(name, m, cap, data):
    # Each vertex supplies the complete reference list in fixed gauges,
    # its noisy rival, intended residual and best possible matrix error.
    refs, gs, eps, expected = list(zip(*data))
    assert all(len(rr) == len(refs[0]) for rr in refs)
    assert all(eigen_bound(q) > 0 for rr in refs for q in rr)
    base, y = order([rr[0] for rr in refs], m, cap)
    for h in range(1, len(refs[0])):
        assert order([rr[h] for rr in refs], m, cap)[1] == y
    rival, u = order(gs, m, cap)
    diffs = [tuple(x-h for x, h in zip(row, old)) for row, old in zip(u, y)]
    assert all(all(abs(x) <= e for x, e in zip(row, eps)) for row in diffs)
    assert any(all(s*x == e for x, e in zip(row, eps)) for s in (-1, 1) for row in diffs)
    return dict(name=name, vertices=len(data), sign_pairs=m, target_rows=base,
                rival_rows=rival, errors=[(str(a), str(b)) for a, b in zip(eps, expected)],
                **errors(gs, refs, expected))


def plus(c):
    return ternary(c, c, c)


def neg_cell(t, e, sign):
    # Use only the plus reference for the one-sided limit at t=0.
    c = F(1, 8)+t
    b = (5*e-16*t)/(3 if sign < 0 else 7)
    assert b*sign >= 0 and e >= 2*t
    x = (e+b)/2
    q = -c-b/2
    g = ternary(q, q, q, x if sign < 0 else (e-3*b)/2, x, x)
    return ((plus(c),), g, e, 2*c+b/2)


def all_cases():
    z = F(0)
    unit = binary(1, 1, 0)
    for lo, hi, part in [(z, F(1, 2), 1), (F(1, 2), F(3, 5), 2)]:
        data = []
        for e in (lo, hi):
            u = min(3*e/2, (1+e)/2)
            data.append(((unit,), binary(1+e, 1+e, u), e, u))
        yield check("square continuous piece " + str(part), 3, 3, data)
    yield check("square jump", 3, 3, [((unit,), binary(F(2, 5), 2+e, 0), e, 1+e)
                                     for e in (F(3, 5), F(7, 10))])
    yield check("square escape begins", 3, 3,
                [((unit,), binary(F(3, 10), 3, 0), F(7, 10), F(2))])
    hexa = binary(1, 1, F(1, 2))
    yield check("hexagonal rebase", 3, 2, [((hexa,), binary(1+e, 1+e, (1+3*e)/2), e, e)
                                           for e in (z, F(1, 10))])
    c0, tmax, emax = F(1, 8), F(3, 200), F(3, 100)
    yield check("two exact endpoint classes", 9, F(5, 2), [
        ((plus(c0), plus(-c0)), ternary(-c0-3*e/2, -c0, -c0, e, e, z), e, 3*e/2)
        for e in (z, emax)])
    yield check("plus reference before jump", 9, F(5, 2), [
        ((plus(c0+t),), ternary(c0+t, c0+t, c0+t, e, z, z), e, e)
        for t, e in ((z, z), (tmax, z), (tmax, emax))])
    cut = 5*emax/16
    for sign, lr in [(-1, (cut, tmax)), (1, (z, cut))]:
        points = [(z, z)] + [(t, emax) for t in lr]
        yield check("minus one-sided regime " + str(sign), 9, F(5, 2),
                    [neg_cell(t, e, sign) for t, e in points])
    # Here t=2e/a, so a*t=2e. Parameter domain is a quadrilateral.
    mx = F(1, 1000)
    cells = [(z, z), (F(1, 100), z), (F(1, 100), mx), (2*mx, mx)]
    data = []
    for t, e in cells:
        q, r = F(1, 10)-t+2*e, F(1, 5)
        data.append(((ternary(t, q, r),), ternary(-t+e/2, q-e/2, r-e/2), e, 2*t-e/2))
    yield check("moving ratio for all 0<a<=1", 9, F(5, 2), data)
    q, r = F(1, 10), F(1, 5)
    yield check("moving family fixed endpoint", 9, F(5, 2), [
        ((ternary(0, q, r),), ternary(0, q, r+3*e/2, z, e, e), e, 3*e/2)
        for e in (z, mx)])


def moving(a, e, case):
    if case < 3:
        t = (F(3, 2) if case == 1 else F(7, 4))*e
        gap = (4-2*a)*t
        P, Q, R = 6*e-4*t, -e, gap-3*e
        x = -e, e, e
        expect = 3*e
    else:
        t = 3*e/(2*a)
        b = 2*t-5*e/2
        P, Q, R = -b, -e, b
        x = -b, e, b
        expect = (F(5, 4)+3/(2*a))*e
    q, r = F(1, 10)-(1-a)*t, F(1, 5)
    assert 0 <= t <= F(1, 100) and 2*t+P/2 == expect
    rival = ternary(-t-P/2, q+Q/2, r+R/2, *x)
    return (ternary(t, q, r),), rival, e, expect


def tenth_pairs():
    # First two triangles use (e, a*e), the third uses (e, e/a).
    for k, (lo, hi) in enumerate([(F(0), F(2, 3)), (F(2, 3), F(6, 7)),
                                   (F(6, 7), F(1))], 1):
        data = [moving(lo, F(0), k), moving(lo, F(1, 1000), k),
                moving(hi, F(1, 1000), k)]
        yield check("ten ordered observations in pairs "+str(k), 10, F(5, 2), data)
    yield check("continuous plus only at ten", 10, 3, [
        ((ternary(c, c, c),), ternary(c, c, c, e, 0, 0), e, e)
        for c in (F(1, 8), F(7, 50)) for e in (F(0), F(3, 100))])


def final_nine():
    # Here t=1/100. At the auxiliary boundary a=0 retain the limiting
    # positive reference. Each triangle is affine in (e,a).
    z = F(0)
    m = F(1, 1000)
    for k, (lo, hi) in enumerate([(175, 200), (100, 175), (0, 100)], 1):
        cell = []
        for e, a in ((z, z), (m, lo*m), (m, hi*m)):
            t, q, r = F(1, 100), F(9, 100)+a/100, F(1, 5)
            b = 7*e-a/25
            P = (b, b/3, e)[k-1]
            h = (e-abs(P))/2
            assert 0 <= h <= e/2 and P == min(b, b/3, e)
            source = ternary(t, q, r)
            candidate = ternary(-t-P/2, q-e/2, r-e/2, h, h, -h)
            cell.append(((source,), candidate, e, 2*t+P/2))
        yield check("nine pairs at the parameter limit "+str(k), 9, F(5, 2), cell)


def main():
    data = list(all_cases()) + list(tenth_pairs()) + list(final_nine())
    for row in data:
        print('%2d pairs   %d vertices  %3d bases   %s' % (
            row['sign_pairs'], row['vertices'], row['unimodular_candidates'], row['name']))
    totals = (len(data), sum(x['vertices'] for x in data),
              sum(x['unimodular_candidates'] for x in data))
    assert totals == (18, 48, 760)
    print('Witnesses passed: %d regions, %d vertices, %d bases' % totals)


if __name__ == '__main__':
    main()
