"""The long four-dimensional examples.

Check four TeX tables, the two lists of nine offsets and the sharp local
constants from exact row sums.  No optimizer, floating arithmetic or saved
spectrum is used.  A sign pair is represented by its member whose first
nonzero coordinate is positive, except that the last coordinate is taken
positive outside the horizontal lattice.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt
from pathlib import Path
import re


A = ((18, -6, 6), (-6, 24, -6), (6, -6, 42))
COLUMNS = ((10, -20, 26), (-14, -8, -22))
TARGET = [0, 4, 8, 16, 20, 24, 28, 32, 32]
FRONT = TARGET[:-2]


def check(condition, *why):
    if not condition:
        raise ArithmeticError(why)


def dot(x, y):
    check(len(x) == len(y), 'dimension')
    return sum(i*j for i, j in zip(x, y))


def norm(v):
    x, y, z = v
    return 18*x*x + 24*y*y + 42*z*z - 12*x*y + 12*x*z - 12*y*z


def row(v):
    return tuple(i*i for i in v) + tuple(
        2*x*y for i, x in enumerate(v) for y in v[i+1:])


def horizontal(limit):
    # A is at least 12I, so the cube is complete.
    r = isqrt(limit // 12)
    for v in product(range(-r, r+1), repeat=3):
        if v > (0, 0, 0) and norm(v) <= limit:
            yield v


def box():
    # Keep both signs here.
    w = set(horizontal(148))
    w.update({tuple(-i for i in v) for v in w})
    w.add((0, 0, 0))
    check(len(w) == 59)
    for i, j, k in w:
        check(abs(k) <= 1 and abs(i)+abs(j) <= 4-abs(k))
        check(norm((i, j, k)) <= 144)
    return sorted(w)


def det(g):
    if not g:
        return 1
    return sum((-1)**i*t*det([r[:i]+r[i+1:] for r in g[1:]])
               for i,t in enumerate(g[0]))


def mul(g, h):
    return tuple(tuple(dot(v, w) for w in zip(*h)) for v in g)


def transpose(g):
    return tuple(zip(*g))


def references():
    check(det(A) == 15552)
    check(all(det([tuple(r[j]-12*(i==j) for j in range(n))
                   for i,r in enumerate(A[:n])]) > 0 for n in (1,2,3)))
    check(sorted(norm(v) for v in horizontal(71)) == [18,24,30,42,48,54,54])
    check(max(map(norm,product(range(-1,2),repeat=3))) == 120)
    s = ((0,-1,-1,-1),(1,0,1,-1),(1,-1,0,1),(1,1,-1,0))
    for sign,x in zip((1,-1),COLUMNS):
        b = ((4,-2,8,3*sign),(-2,4,2,-1),(-2,-2,2,1),(0,0,0,1))
        m = tuple(tuple(s[i][j]+3*sign*(i==j) for j in range(4)) for i in range(4))
        jb = [tuple(v*c for c in row) for v,row in zip((-1,-1,1,1), b)]
        check(abs(det(b)) == abs(det(m)) == 144)
        check(all(c%12 == 0 for r in mul(m,jb) for c in r))
        check(mul(m,transpose(m)) == tuple(tuple(12*(i==j) for j in range(4))
                                           for i in range(4)))
        for d in (0,1):  # affine in d
            db = [tuple(v*c for c in row) for v,row in zip((1,2,3,2*d-14), b)]
            q = tuple(tuple(2*t for t in row)+(u,) for row,u in zip(A,x))+(x+(2*d,),)
            check(mul(transpose(b),db) == q)
            check(det(q) == 16*det(A)*(d-7))
    false = (-2,-20,18)
    test = tuple(tuple(2*t for t in row)+(u,) for row,u in zip(A,false))+(false+(42,),)
    check(det(test)>0)
    offsets = [norm(v)+dot(false,v) for v in box()]
    check(sorted(n for n in offsets if n <= 32) == TARGET[:-1])


def table():
    w = box()
    def bottom(x, y, z):
        line = sorted((norm(v)+x*v[0]+y*v[1], v) for v in w if v[2] == z)
        cost, v = line[0]
        check(abs(v[0])+abs(v[1]) <= 1 and line[1][0] >= cost+4)
        return cost

    rows, good = [], []
    for x, y in product((2, 10, 14), (0, 4, -4, 8, -8, 16, -16, 20, -20)):
        base = [norm(v)+dot((x,y,0),v) for v in w if not v[2]]
        base = sorted(n for n in base if n <= 32)
        small = [n for n in base if n < 32]
        if Counter(small)-Counter(FRONT):
            continue
        missing = min(set(FRONT)-set(small))
        options = []
        for sign in (-1, 1):
            c = bottom(x, y, sign)
            z = sign*(missing-c)
            outside = [norm(v)+dot((x,y,z),v) for v in w if v[2]]
            add = sorted(n for n in outside if n <= 32)
            fits = sorted(base+add)[:9] == TARGET
            if fits:
                good.append((x, y, z))
                check(sorted(base+add) == TARGET)
            options.append(dict(sign=sign, minimum=c, third=z, add=add, fits=fits))
        rows.append(dict(first=x, second=y, base=base, missing=missing, options=options))
    check(len(rows) == 5 and good == [COLUMNS[0], tuple(-t for t in COLUMNS[1])])
    return rows


def outside(x):
    offsets = sorted((norm(v)+dot(x,v), v) for v in box()
                     if norm(v)+dot(x,v) <= 32)
    check([n for n,v in offsets] == TARGET)
    return [v+(1,) for n,v in offsets]


def coefficient_witnesses():
    # Coordinates for a perturbation are 11 22 33 44 12 13 14 23 24 34.
    # Each term in the last list is a vector and a rational coefficient.
    return [
        (898, (10, -20, 26), '33/32',
         32, (0, 0, 2, 32, 0, 0, 0, 0, 0, 33),
         [((0, 0, 4, 0), '1/32'),
          ((0, 0, 0, 1), '1/2'),
          ((0, 0, -1, 1), '-1/2')]),
        (898, (-14, -8, -22), '33/32',
         32, (0, 0, -2, -32, 0, 0, 0, 0, 0, 33),
         [((0, 0, 4, 0), '-1/32'),
          ((0, 0, 0, 1), '-1/2'),
          ((0, 0, 1, 1), '1/2')]),
        (8026, (10, -20, 26), '10785819/10758136',
         10758136, (-23400, 13300, 55366, 10758136, 3050, 0, 11700, -3050, -9700, 10785819),
         [((0, 1, -1, 1), '-1031/1344767'),
          ((-3, -1, 14, 0), '87/1344767'),
          ((-1, 6, 14, 0), '5/8068602'),
          ((0, 0, 0, 1), '1729178/4034301'),
          ((-2, 0, 14, 0), '80239/32274408'),
          ((1, 0, -1, 1), '-575945/8068602'),
          ((-22, -2, 2, 0), '-117/5379068'),
          ((1, 0, 0, 1), '569759/8068602'),
          ((1, 1, 0, 1), '1031/1344767'),
          ((0, 0, -1, 1), '-1726085/4034301')]),
        (8026, (-14, -8, -22), '20341821/20289446',
         324631136, (203078, 966216, -1676000, -324631136, -203078, -355903, 101539, 0, -483108, 325469136),
         [((5, 2, 13, 0), '-1/20289446'),
          ((1, 1, 0, 1), '-1195/20289446'),
          ((-2, 18, 2, 0), '1175/81157784'),
          ((0, 0, 0, 1), '-4358145/10144723'),
          ((2, 19, 2, 0), '155/10144723'),
          ((0, 1, 0, 1), '-1426043/20289446'),
          ((0, 2, 14, 0), '-207081/81157784'),
          ((-1, 0, 0, 1), '-1195/20289446'),
          ((0, 1, 1, 1), '713619/10144723'),
          ((0, 0, 1, 1), '8717485/20289446')]),
    ]


def certify(d, x, claim, den, h, terms):
    """Upper by a row identity, lower by one attaining direction."""
    cap = d+32
    plane = sorted(horizontal(cap))
    all_rows = [v+(0,) for v in plane]+outside(x)
    eligible = set(all_rows)
    for v, _ in terms:
        check(v in eligible or tuple(-a for a in v) in eligible, 'unheard row', v)
    identity = [sum(F(b)*row(v)[i] for v,b in terms) for i in range(10)]
    check(identity == [0]*9+[1], 'wrong entry', d, x)
    value = F(claim)
    check(sum(abs(F(b)) for _,b in terms) == value)
    check(len(h) == 10 and den > 0 and F(h[9],den) == value)
    check(max(abs(dot(h,row(v))) for v in all_rows) == den, 'bad direction', d, x)
    check(max(map(abs,h)) == h[9])
    # H_14 and H_24: the bound 1 + 1/(2 k_i^2) of Section 12 is at most the claim.
    # The ternary block and H_44 are bounded in the text (Section 10), not here.
    for a in (18,24):
        check(1+F(1, 2*isqrt(cap//a)**2) <= value)
    # There is an axial translate for each coordinate, with one sign.
    check(all(any(sum(map(abs, v[:3])) == 1 and v[i] for v in outside(x))
              for i in range(3)))
    return dict(d=d, x=x, pairs=len(all_rows), observations=2*len(all_rows)-1,
                final_pairs=2+sum(norm(v)==cap for v in plane),
                sharp=claim, dual_terms=len(terms))


def check_limit():
    # B/sqrt(21) is the horizontal part of the asymptotic witness.
    b = ((-48,24,21), (24,-108,0), (21,0,189))
    # Characteristic polynomial of A^{-1} B.  Coefficients are checked
    # at four points, sufficient for an identity of cubics.
    def poly(t):
        return det([[t*A[i][j]-b[i][j] for j in range(3)] for i in range(3)])
    check(det(A)==15552)
    for t in range(4):
        check(poly(t)==(t*t-21)*(15552*t-poly(0)//21))
    check(abs(poly(0)) < 4*21*15552)
    for v in outside(COLUMNS[1]):
        # Signed numerator of the coefficient of 1/(sqrt(21)*cap).
        k = v[2]
        n = dot(v[:3], tuple(dot(r, v[:3]) for r in b)) + 108*v[1] - 189*k
        check(k in (0,1) and -216 <= (1-2*k)*n <= 0, v, n)
    return dict(det=det(A), third_root=str(F(poly(0),21*15552)))


def printed_tables(source, rows, certificates):
    """Compare the four numeric tables in long.tex to exact calculations.

    The reader expects the supplied TeX table layout. The two offset-32
    rows may be permuted separately in each column. Keep all multiplicities.
    """
    blocks = re.findall(r'\\midrule\s*(.*?)\\bottomrule', source, re.S)
    check(len(blocks) == 4, 'expected four numeric tables in long.tex')

    def read(block, width):
        data = []
        for line in block.split(r'\\'):
            if not line.strip():
                continue
            cells = [''.join(s.replace(r'\,', '').split()) for s in line.split('&')]
            check(len(cells) == width, 'table row', line)
            data.append(cells)
        return data

    def triple(s):
        check(re.fullmatch(r'\(-?\d+,-?\d+,-?\d+\)', s), 'coordinate triple', s)
        return tuple(map(int, s[1:-1].split(',')))

    found = {}
    for d, observations, plus, minus in read(blocks[0], 4):
        for x, result in zip(COLUMNS, (plus, minus)):
            key = (int(d), x)
            check(key not in found, 'duplicate constant', key)
            found[key] = (int(observations), F(result))
    exact = {(r['d'], r['x']): (r['observations'], F(r['sharp'])) for r in certificates}
    check(found == exact and len(exact) == 4, 'constants or observation counts')

    printed = [[], []]
    for cells in read(blocks[1], 6):
        for j in (0, 3):
            f, plus, minus = cells[j:j+3]
            if not (f or plus or minus):
                continue
            for i, s in enumerate((plus, minus)):
                printed[i].append((int(f), triple(s)))
    for x, col in zip(COLUMNS, printed):
        actual = [(norm(v)+dot(x,v), v) for v in box() if norm(v)+dot(x,v) <= 32]
        check(Counter(actual) == Counter(col), 'printed offsets and triples', x,
              'missing', Counter(actual)-Counter(col), 'extra', Counter(col)-Counter(actual))

    horizontal = read(blocks[2], 4)
    outside_rows = read(blocks[3], 4)
    check(len(rows) == len(horizontal) == len(outside_rows) == 5, 'row count')
    ordered = sorted(rows, key=lambda r: (r['first'], r['second']))
    for row, a, b in zip(ordered, horizontal, outside_rows):
        p, q = str(row['first']), str(row['second'])
        check(a[:2] == b[:2] == [p, q], 'row labels', p, q)
        check(list(map(int, a[2].split(','))) == row['base'] and
              int(a[3]) == row['missing'], 'horizontal offsets', p, q)
        for token, opt in zip(b[2:], row['options']):
            additions = ','.join(map(str, opt['add']))
            expected = f"({opt['third']}|{additions})"
            if opt['fits']:
                expected = r'\mathbf{' + expected + '}'
            check(token == expected, 'outside offsets', p, q, token, expected)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--json', action='store_true', help='print tables in JSON')
    args = p.parse_args()
    references()
    tab = table()
    checks = [certify(*cert) for cert in coefficient_witnesses()]
    lim = check_limit()
    printed_tables(Path(__file__).with_name('long.tex').read_text(encoding='utf-8'), tab, checks)
    if args.json:
        print(json.dumps(dict(rows=tab, certificates=checks, limit=lim), indent=2))
    else:
        print('Five horizontal choices, two columns up to sign')
        for r in checks:
            print('d = {d}, {x}, {observations} observations, {final_pairs} pairs in last shell, C = {sharp}'.format(**r))
        print('References, one-short failure and asymptotic certificate passed')


if __name__ == '__main__':
    main()
