#!/usr/bin/env python3
"""Checks the examples, the theorems and the main steps of the paper

    Regular polygons and the convex hull of two touching copies

Python 3, no other packages. Run it with  python3 verify.py  in the folder that contains polygons.json.
The last line is CONFIRMED, or the program stops with an error.

The question. Take a convex polygon P and a second copy of P that has at least one point in common with P. The copy
is made by a translation, by a reflection in a point or by a reflection in a line. Choose the copy so that the convex
hull of both is as large as possible, and divide the area of this hull by the area of P. This gives three numbers:
translations(P), points(P), and for lines the test lines_at_most(P, B), which says whether the number is at most B.
Has the regular polygon with m vertices the smallest numbers among all convex polygons with m vertices?

All polygons that are given by their vertices are treated with whole numbers and fractions, without rounding. Only the
numbers of the regular polygons are floating point numbers. They are compared with a margin of 0.000001.
"""
import json
import os
import random
import time
from fractions import Fraction as Fr
from functools import cmp_to_key
from math import cos, gcd, hypot, pi, sin, sqrt, tan

MARGIN = 1e-6
SMALLEST_LINE = {}        # values for the table that is printed at the end


# ------------------------------------------------------------------ polygons
def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def minus(a, b):
    return (a[0] - b[0], a[1] - b[1])


def hull(points):
    """The vertices of the convex hull, counterclockwise."""
    pts = sorted(set(points))

    def half(seq):
        h = []
        for q in seq:
            while len(h) > 1 and cross(minus(h[-1], h[-2]), minus(q, h[-2])) <= 0:
                h.pop()
            h.append(q)
        return h[:-1]
    return half(pts) + half(pts[::-1])


def twice_area(p):
    return sum(cross(a, b) for a, b in zip(p, p[1:] + p[:1]))


def fractions(vertices):
    return [(Fr(x), Fr(y)) for x, y in vertices]


# ------------------------------------------------------------------ the three numbers, from the definition
def translations(P):
    """The hull area is a convex function of the translation, so the largest hull belongs to a vertex of P-P."""
    ts = {minus(a, b) for a in P for b in P}
    return max(twice_area(hull(P + [(x + t[0], y + t[1]) for x, y in P])) for t in ts) / twice_area(P)


def points(P):
    """The hull area is a convex function of the center z, so the largest hull belongs to a vertex z of P."""
    return max(twice_area(hull(P + [(2 * z[0] - x, 2 * z[1] - y) for x, y in P])) for z in P) / twice_area(P)


def line(P, u):
    """The number for the line that touches P and has the outer normal u."""
    h, n = max(dot(p, u) for p in P), dot(u, u)
    image = [(p[0] - 2 * (dot(p, u) - h) * u[0] / n, p[1] - 2 * (dot(p, u) - h) * u[1] / n) for p in P]
    return twice_area(hull(P + image)) / twice_area(P)


def directions(P):
    """All normals and directions of the sides, sorted by the angle. Between two neighbors the highest, the lowest and
    the outermost vertex of P (seen from the touching line) stay the same."""
    found = set()
    for a, b in zip(P, P[1:] + P[:1]):
        x, y = minus(b, a)
        if isinstance(x, Fr):
            k = x.denominator * y.denominator
            x, y = int(x * k), int(y * k)
            k = gcd(x, y)
            x, y = Fr(x // k), Fr(y // k)
        found |= {(x, y), (-y, x), (-x, -y), (y, -x)}
    upper = [d for d in found if d[1] > 0 or (d[1] == 0 and d[0] > 0)]
    lower = [d for d in found if d not in upper]
    turn = cmp_to_key(lambda a, b: -1 if cross(a, b) > 0 else 1 if cross(a, b) < 0 else 0)
    return sorted(upper, key=turn) + sorted(lower, key=turn)


def pieces(P):
    """For every pair u, w of neighboring directions: the hull for the normal d between them has the area
    c + <a,d><b,Rd>/|d|^2, where R is the rotation by 90 degrees."""
    n, S, D = len(P), twice_area(P), directions(P)
    for u, w in zip(D, D[1:] + D[:1]):
        d = (u[0] + w[0], u[1] + w[1])
        r = (-d[1], d[0])
        out = max(P, key=lambda p: dot(p, d))
        top, low = max(range(n), key=lambda i: dot(P[i], r)), min(range(n), key=lambda i: dot(P[i], r))
        cap, i = [P[low]], low
        while i != top:
            i = (i + 1) % n
            cap.append(P[i])
        b = minus(P[top], P[low])
        a = (2 * out[0] - P[top][0] - P[low][0], 2 * out[1] - P[top][1] - P[low][1])
        yield u, w, S - twice_area(cap), a, b


def lines_at_most(P, B):
    """True if no touching line gives a hull above B times the area. B|P| - hull is a quadratic form in d, divided by
    |d|^2, and it has to be nonnegative on every cone between two neighboring directions."""
    S = twice_area(P)
    for u, w, c, a, b in pieces(P):
        k = B * S - 2 * c

        def form(s, t):
            return k * dot(s, t) - dot(a, s) * (b[1] * t[0] - b[0] * t[1]) - dot(a, t) * (b[1] * s[0] - b[0] * s[1])
        f, g, h = form(u, u), form(w, w), form(u, w)
        if f < 0 or g < 0 or (h < 0 and h * h > f * g):
            return False
    return True


def lines(P):
    """The number for line reflections in floating point numbers: largest value of the pieces."""
    P = [(float(x), float(y)) for x, y in P]
    best, S = 0.0, twice_area(P)
    for u, w, c, a, b in pieces(P):
        A, B, C = a[0] * b[1], a[1] * b[1] - a[0] * b[0], -a[1] * b[0]     # <a,d><b,Rd> = A cos^2 + B sin cos + C sin^2
        for d in (u, w):
            best = max(best, c + (A * d[0] ** 2 + B * d[0] * d[1] + C * d[1] ** 2) / dot(d, d))
        r = hypot(A - C, B)
        if r > 0:                                                        # direction with the angle phi/2, or opposite
            x = sqrt(max(0.0, (1 + (A - C) / r) / 2))
            y = sqrt(max(0.0, (1 - (A - C) / r) / 2)) * (1 if B >= 0 else -1)
            for d in ((x, y), (-x, -y)):
                if cross(u, d) >= 0 and cross(d, w) >= 0:
                    best = max(best, c + (A + C + r) / 2)
    return 2 * best / S


# ------------------------------------------------------------------ the regular polygons (Proposition 3.1)
def regular(m):
    return [(cos(2 * pi * i / m), sin(2 * pi * i / m)) for i in range(m)]


def T(m):
    x = pi / m
    if m % 4 == 0:
        return 1 + 8 / (m * sin(2 * x))
    if m % 4 == 2:
        return 1 + 4 / (m * sin(x))
    return 1 + 2 * cos(x / 2) ** 2 / (m * sin(x / 2) * cos(x))


def Q(m):
    x = pi / m
    if m % 2 == 0:
        return T(m)
    return 1 + 2 * (1 + (1 if m % 4 == 3 else -1) * sin(x / 2) ** 3) / (m * sin(x / 2) * cos(x))


def W(m):
    x = pi / m
    if m % 4 == 0:
        return T(m)
    if m % 4 == 2:
        return 1 + 2 / (m * tan(x / 2) * cos(x))
    return Q(m)


def test_regular(largest):
    for m in range(3, largest + 1):
        P = regular(m)
        for value, formula in ((translations(P), T(m)), (points(P), Q(m)), (lines(P), W(m))):
            assert abs(value - formula) < 1e-9, m
    assert abs(Q(5) - (3 - 1 / sqrt(5))) < 1e-12 and abs(W(6) - (5 / 3 + 4 * sqrt(3) / 9)) < 1e-12
    print('Proposition 3.1: the formulas agree with the definition for the regular m-gon, m = 3 to %d' % largest)


# ------------------------------------------------------------------ the polygons of the paper
def test_examples(records):
    """Exact values of the polygons in polygons.json, and the comparison with the regular polygon."""
    wins = {'translations': {}, 'points': {}, 'lines': {}}
    for r in records:
        P, m = fractions(r['vertices']), len(r['vertices'])
        assert hull(P) == P[P.index(min(P)):] + P[:P.index(min(P))], r['name']        # convex, counterclockwise, m vertices
        out, test = [], {'translations': translations, 'points': points}
        for kind in test:
            exact, bound = kind in r, kind + ' at most' in r
            if exact or bound:
                value, limit = test[kind](P), Fr(r[kind if exact else kind + ' at most'])
                assert value == limit if exact else limit - Fr(1, 10000) < value <= limit, r['name']
                wins[kind].setdefault(m, []).append(limit)
                out.append('%s %s%s' % (kind, 'at most ' if bound else '%s = ' % limit, '%.5f' % limit))
        if 'lines at most' in r:
            assert lines_at_most(P, Fr(r['lines at most'])), r['name']
            assert not lines_at_most(P, Fr(r['lines at most']) - Fr(1, 10000)), r['name']     # the bound is not wasteful
            wins['lines'].setdefault(m, []).append(Fr(r['lines at most']))
            out.append('lines at most %s = %.5f' % (r['lines at most'], Fr(r['lines at most'])))
        print('  %-22s %2d vertices: %s' % (r['name'], m, ', '.join(out)))
    for kind, number in (('translations', T), ('points', Q), ('lines', W)):
        for m, values in wins[kind].items():
            assert min(values) < number(m) - MARGIN, (kind, m)
    octagon = next(fractions(r['vertices']) for r in records if r['name'] == 'octagon O')
    copy = [(x + 18, y) for x, y in octagon]
    assert sorted(copy) == sorted((18 - x, -y) for x, y in octagon) == sorted((18 - x, y) for x, y in octagon)
    assert twice_area(octagon) == 2 * 204 and twice_area(hull(octagon + copy)) == 2 * 492
    assert line(octagon, (Fr(1), Fr(0))) == Fr(41, 17) and Fr(24, 17) ** 2 < 2
    return wins


# ------------------------------------------------------------------ Theorem 1.1
def pulled(m, factor):
    """The regular m-gon (4 divides m), one pair of opposite vertices pulled out, the perpendicular pair pushed in."""
    P = regular(m)
    for i, f in ((0, factor), (m // 2, factor), (m // 4, 1 / factor), (3 * m // 4, 1 / factor)):
        P[i] = (f * P[i][0], f * P[i][1])
    return P


def test_theorem_1(wins, largest):
    by = {'pulled': 0, 'fewer vertices': 0, 'polygons.json': set()}
    for m in range(7, largest + 1):
        if m % 4 == 2:
            continue
        if m % 4 == 0:
            x = pi / m
            f, gain = 1 / cos(x) ** 2, tan(x) ** 4 * cos(x) ** 2          # gain = f + 1/f - 2
            assert gain > 0 and T(m) == Q(m) == W(m)
            if m <= 400:                                                  # for larger m the gain is lost in rounding
                assert abs(f + 1 / f - 2 - gain) < 1e-12 and 1 + 4 / ((m / 2 + 2 * gain) * sin(2 * x)) < T(m)
            if m <= 40:
                for factor in (f, (1 + f) / 2, 1 + 1e-4):
                    P = pulled(m, factor)
                    assert len(hull(P)) == m
                    value = 1 + 4 / (m / 2 * sin(2 * x) + 2 * sin(2 * x) * (factor + 1 / factor - 2))
                    assert abs(lines(P) - value) < 1e-9 and value < W(m)
                    if m <= 16:
                        assert translations(P) < value + 1e-9 and points(P) < value + 1e-9
            by['pulled'] += 1
            continue
        k = m - 1 if m % 4 == 3 else m - 3
        for kind, few, all_ in (('translations', T(k), T(m)), ('points', T(k), Q(m)), ('lines', W(k), W(m))):
            if few < all_ - 1e-12:
                by['fewer vertices'] += 1
            else:
                assert min(wins[kind][m]) < all_ - MARGIN
                by['polygons.json'].add((m, kind))
    assert by['polygons.json'] == {(9, 'translations')} | {(m, 'lines') for m in (9, 13, 17, 21, 25)}
    print('Theorem 1.1: all m from 7 to %d that are not 2 mod 4. The regular polygon with fewer vertices is not enough for %s'
          % (largest, ', '.join('%d (%s)' % z for z in sorted(by['polygons.json']))))


def test_estimates():
    """The numbers in the estimates of Section 4, with 3.1415 < pi < 3.1416."""
    over = Fr(31416, 10000)
    x = over / 7
    assert max(Fr(7, 6) ** 2, Fr(13, 10) ** 2) < Fr(7, 4) - Fr(21, 320) * x * x
    x, r = over / 11, Fr(11, 10)
    assert Fr(5, 12) * r ** 2 + (r ** 4 / 24 + Fr(121, 1920)) * x * x < Fr(13, 24)
    x, r = over / 29, Fr(29, 26)
    assert Fr(5, 12) * r ** 2 + x / 8 + (r ** 4 / 24 + Fr(121, 1920)) * x * x < Fr(13, 24)
    for i in range(50, 451):                                              # below 0.05 the differences are lost in rounding
        z = i / 1000
        S, U = sin(z / 2) / (z / 2), tan(z / 2) / (z / 2)
        assert S * (1 - tan(z / 2) ** 2) < 1 - 7 * z ** 2 / 24 + 7 * z ** 4 / 640
        assert S * cos(z) < 1 - 13 * z ** 2 / 24 + 121 * z ** 4 / 1920
        assert U * cos(z) > 1 - 5 * z ** 2 / 12 - z ** 4 / 24 and sin(z) / z > 1 - z ** 2 / 6
    assert W(6) < 2.4365 < 2.4408 < Q(7) and T(6) < 2.3334 < 2.3547 < Q(9)
    print('Section 4: the estimates')


# ------------------------------------------------------------------ random polygons
def random_polygon(rng, n, size=30, symmetric=False):
    """Convex polygon with n vertices: random sides that add up to 0, in the order of their directions."""
    while True:
        k = n // 2 if symmetric else n - 1
        s = [(rng.randint(-size, size), rng.randint(-size, size)) for _ in range(k)]
        s = s + [(-x, -y) for x, y in s] if symmetric else s + [(-sum(x for x, _ in s), -sum(y for _, y in s))]
        p, q = [], (0, 0)
        for d in sorted(s, key=cmp_to_key(lambda a, b: compare(a, b))):
            p.append(q)
            q = (q[0] + d[0], q[1] + d[1])
        if (0, 0) not in s and len(hull(p)) == n:
            if symmetric:                                                 # put the center at the origin
                c = (Fr(p[0][0] + p[k][0], 2), Fr(p[0][1] + p[k][1], 2))
                p = [minus(z, c) for z in p]
            return fractions(p)


def compare(a, b):
    ha, hb = (a[1], a[0]) < (0, 0), (b[1], b[0]) < (0, 0)
    if ha != hb:
        return 1 if ha else -1
    return -1 if cross(a, b) > 0 else 1 if cross(a, b) < 0 else 0


def test_formulas(rng, count):
    """Lemmas 2.1 and 5.1, and the test for line reflections against the definition."""
    for _ in range(count):
        P = random_polygon(rng, rng.randint(3, 8))
        S, t, c = twice_area(P), translations(P), points(P)
        D = [minus(a, b) for a in P for b in P]
        assert t == 1 + 2 * max(cross(a, b) for a in D for b in D) / S and c >= t
        value = lines(P)
        assert value >= t - Fr(1, 10 ** 9)
        assert lines_at_most(P, Fr(value) + Fr(1, 10 ** 6)) and not lines_at_most(P, Fr(value) - Fr(1, 10 ** 6))
        for _ in range(3):
            u = (Fr(rng.randint(-50, 50)), Fr(rng.randint(1, 50)))
            assert line(P, u) <= Fr(value) + Fr(1, 10 ** 9)
        P = random_polygon(rng, 2 * rng.randint(2, 5), symmetric=True)
        S = twice_area(P)
        assert translations(P) == points(P) == 1 + 8 * max(cross(a, b) for a in P for b in P) / S
        best = max(float(cross(a, b)) + sqrt(dot(a, a) * dot(b, b)) for a in P for b in P)
        assert abs(lines(P) - 1 - 4 * best / S) < 1e-9
    print('Lemmas 2.1 and 5.1: %d random polygons and as many symmetric ones' % count)


# ------------------------------------------------------------------ hexagons (Section 5)
def test_hexagons(rng, count):
    """Four vertices of a convex hexagon span at least 2/3 of its area. Steps of the proof in the coordinates used there."""
    least, cases = Fr(1), {'same side': 0, 'opposite sides': 0, 'neighboring sides': 0}
    for number in range(count):
        if number % 3:
            P = random_polygon(rng, 6)
        else:                                                             # close to the affine regular hexagon
            P = [(100 * x + rng.randint(-12, 12), 100 * y + rng.randint(-12, 12))
                 for x, y in ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1))]
            if hull(P) != P[P.index(min(P)):] + P[:P.index(min(P))]:
                continue
            P = fractions(P)
        four = [(i, j, k, l) for i in range(6) for j in range(i) for k in range(j) for l in range(k)]
        size, best = max((twice_area([P[i] for i in f[::-1]]), f[::-1]) for f in four)
        least = min(least, size / twice_area(P))
        gaps = [(best[(i + 1) % 4] - best[i]) % 6 - 1 for i in range(4)]
        if 2 in gaps:
            cases['same side'] += 1
        elif gaps in ([1, 0, 1, 0], [0, 1, 0, 1]):
            cases['opposite sides'] += 1
        else:
            cases['neighboring sides'] += 1
            s = next(i for i in range(4) if gaps[i] and gaps[(i + 1) % 4])
            a1, a2, a3, a4 = (P[best[(s + i) % 4]] for i in range(4))
            check_neighboring(a1, P[(best[s] + 1) % 6], a2, P[(best[(s + 1) % 4] + 1) % 6], a3, a4)
        if number < count // 10:
            assert points(P) >= translations(P) >= 1 + 2 * size / twice_area(P) >= Fr(7, 3)
    assert least > Fr(2, 3)
    H = fractions([(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)])
    assert translations(H) == points(H) == Fr(7, 3)
    for i in range(1, 12):                                                # two polynomials of degree 4 that agree at 11 places
        p = Fr(i, 7)
        assert corner(p) == ((1 - p) ** 4 - p ** 4) / 2
    print('Lemma 5.2: %d random hexagons (%s), least share %.5f > 2/3' % (
        sum(cases.values()), ', '.join('%s %d' % z for z in cases.items()), least))


def corner(p):
    """The linear function F of the proof at the third corner k = r' = (1-p)/2."""
    k = (1 - p) / 2
    return k - p * p * (k + Fr(1, 2)) - p * (3 - 5 * p) * k


def check_neighboring(a1, b, a2, c, a3, a4):
    """The coordinates and the inequalities in the last case of the proof, for a hexagon whose best quadrilateral is a1a2a3a4.
    There E >= 1/2 is assumed. Here d = 1/2 - E is kept, and it has to be positive."""
    X, Y = minus(a3, a1), minus(a4, a2)
    M = cross(X, Y)
    s = cross(minus(a2, a1), Y) / M                                       # the diagonals meet at a1 + s X
    o = (a1[0] + s * X[0], a1[1] + s * X[1])

    def place(z):
        z = minus(z, o)
        return cross(z, Y) / M, cross(X, z) / M
    (p, zero), (null, q) = place(a1), place(a2)
    assert zero == null == 0
    p, q, (x, y), (z, v) = -p, -q, place(b), place(c)
    x, y, v = -x, -y, -v
    if 2 * p < 1:
        p, x, y, z, v = 1 - p, z, v, x, y                                 # reflection in the vertical axis
    s, r, r1, g, g1 = 1 - p, q - y, q - v, p - x, 1 - p - z
    e, e1 = p * y + q * x - p * q, s * v + q * z - s * q
    k, d = q - Fr(1, 2), Fr(1, 2) - e - e1
    assert min(x, y, z, v, r, r1, g, g1) >= 0 and d > 0
    assert e <= min(1 - q, 1 - p) and e1 <= 1 - q
    assert p * r + s * r1 + q * (g + g1) == k + d
    assert z * r + x * r1 >= k - d
    assert r + g1 >= (p - g) * (q - r1)
    assert e1 == s * (q - r1) - q * g1


# ------------------------------------------------------------------ pentagons (Section 7)
def test_pentagons(rng, count):
    for _ in range(count):
        P = random_polygon(rng, 5)
        S = twice_area(P)
        ear = [twice_area([P[i - 1], P[i], P[(i + 1) % 5]]) for i in range(5)]
        assert S * S - S * sum(ear) + sum(ear[i] * ear[i - 1] for i in range(5)) == 0
        top = max(ear)
        assert 2 * S < 5 * top or (2 * S - 5 * top) ** 2 < 5 * top ** 2    # 2S < (5 + sqrt 5) top
        assert points(P) >= 2 + 2 * top / S
    A = Fr(1, 8)                                                          # the case left open in the source
    C, area = Fr(5, 2), 2 * A + Fr(1, 4)
    assert 2 * area + 2 * A == C * area and 1 + 2 * A == C * area
    print('Section 7: %d random pentagons' % count)


# ------------------------------------------------------------------ symmetric polygons (Theorem 1.3)
def test_symmetric(rng, count):
    for _ in range(count):
        m = rng.choice((6, 10, 14))
        K = random_polygon(rng, 2 * rng.randint(2, m // 2), symmetric=True)
        M, S = max(cross(a, b) for a in K for b in K), twice_area(K)
        polar = [((b[1] - a[1]) / cross(a, b), (a[0] - b[0]) / cross(a, b)) for a, b in zip(K, K[1:] + K[:1])]
        assert S <= M * M * twice_area(polar)
        assert S * twice_area(polar) / 4 < (m * sin(pi / m)) ** 2 + 1e-9
        assert 1 + 8 * M / S > T(m) - 1e-9
    print('Theorem 1.3: %d random symmetric polygons' % count)


def main():
    start, rng = time.time(), random.Random(1302)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'polygons.json'), encoding='utf-8') as f:
        records = json.load(f)['polygons']
    print('Polygons of the paper, exact')
    wins = test_examples(records)
    test_regular(16)
    test_theorem_1(wins, 4000)
    test_estimates()
    test_formulas(rng, 60)
    test_hexagons(rng, 3000)
    test_pentagons(rng, 400)
    test_symmetric(rng, 300)
    print(' m   translations: regular, found   points: regular, found   lines: regular, found')
    for m in range(5, 14):
        row = [(f(m), min([float(v) for v in wins[kind].get(m, [])] or [0]))
               for kind, f in (('translations', T), ('points', Q), ('lines', W))]
        print('%2d ' % m + '   '.join('%.5f %s' % (a, '%.5f' % b if b else '-      ') for a, b in row))
    print('%.0f seconds' % (time.time() - start))
    print('CONFIRMED')


if __name__ == '__main__':
    main()
