#!/usr/bin/env python3
"""Second check of the paper

    Regular polygons and the convex hull of two touching copies

It shares no code with verify.py and takes other ways wherever there is a choice. Python 3, no other packages. Run it with
python3 second_check.py  in the folder that contains polygons.json. The last line is CONFIRMED, or the program stops with
an error.

What is different here:
- Hulls are found by walking around the points (gift wrapping).
- Translations: only the determinants of differences of vertices are used, formula (2.1), no hull.
- Line reflections: the hull area is a smooth function of the angle between two critical angles, and its second derivative
  is bounded. So the values at finitely many angles, computed without rounding, give a bound for all angles. Intervals are
  halved until the bound is good enough.
- Regular polygons: other formulas, and a fine grid of angles.
- Hexagons: they are built from the pieces of their long diagonals, as in the paper of Ismailescu, Kim and Wang, and the
  inequalities of the last case of the proof are tested on a grid of all possible coordinates.
"""
import itertools
import json
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path


def turn(o, a, b):
    """Positive if o, a, b make a left turn."""
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def wrap(cloud):
    """Corners of the convex hull, counterclockwise, by gift wrapping."""
    cloud = list(dict.fromkeys(cloud))
    first = min(cloud)
    corners, here = [], first
    while True:
        corners.append(here)
        there = cloud[0] if cloud[0] != here else cloud[1]
        for q in cloud:
            if q == here:
                continue
            t = turn(here, there, q)
            if t < 0 or (t == 0 and abs(q[0] - here[0]) + abs(q[1] - here[1]) > abs(there[0] - here[0]) + abs(there[1] - here[1])):
                there = q
        here = there
        if here == first:
            return corners


def double_area(corners):
    total = 0
    for i in range(1, len(corners) - 1):
        total += turn(corners[0], corners[i], corners[i + 1])
    return total


def convex(V):
    """V is a convex polygon, counterclockwise: any three corners in their cyclic order make a left turn."""
    return all(turn(a, b, c) > 0 for a, b, c in itertools.combinations(V, 3))


def ratio(a, b):
    return Fraction(a, b) if isinstance(a, (int, Fraction)) and isinstance(b, (int, Fraction)) else a / b


# ---------------------------------------------------------------- the three numbers
def by_translations(V):
    steps = [(a[0] - b[0], a[1] - b[1]) for a, b in itertools.combinations(V, 2)]
    top = max(abs(s[0] * t[1] - s[1] * t[0]) for s, t in itertools.combinations(steps, 2))
    return 1 + ratio(2 * top, double_area(V))


def by_points(V):
    top = 0
    for z in V:
        top = max(top, double_area(wrap([(x - z[0], y - z[1]) for x, y in V] + [(z[0] - x, z[1] - y) for x, y in V])))
    return ratio(top, double_area(V))


def mirrored(V, a, b):
    """Number for the reflection in the touching line with the outer normal (a, b). With whole numbers there is no rounding:
    everything is multiplied by n = a*a + b*b."""
    n = a * a + b * b
    far = max(a * x + b * y for x, y in V)
    cloud = [(n * x, n * y) for x, y in V]
    cloud += [(n * x - 2 * (a * x + b * y - far) * a, n * y - 2 * (a * x + b * y - far) * b) for x, y in V]
    return ratio(double_area(wrap(cloud)), n * n * double_area(V))


def angle_between(u, w):
    return math.atan2(u[0] * w[1] - u[1] * w[0], u[0] * w[0] + u[1] * w[1])


def lines_below(V, bound):
    """Proves that no reflection in a line gives more than the bound. V has whole coordinates."""
    critical = []
    for i in range(len(V)):
        dx, dy = V[i][0] - V[i - 1][0], V[i][1] - V[i - 1][1]
        critical += [(dx, dy), (-dy, dx), (-dx, -dy), (dy, -dx)]
    critical.sort(key=lambda d: math.atan2(d[1], d[0]))
    wide = max(math.hypot(a[0] - b[0], a[1] - b[1]) for a, b in itertools.combinations(V, 2))
    bend = 8.001 * wide * wide / float(double_area(V))                     # bound for the second derivative of the number
    value = {}

    def number(d):
        if d not in value:
            value[d] = mirrored(V, *d)
        return value[d]
    todo = [(critical[i - 1], critical[i]) for i in range(len(critical)) if angle_between(critical[i - 1], critical[i]) != 0]
    while todo:
        u, w = todo.pop()
        step = angle_between(u, w)
        assert step > 0
        top = max(number(u), number(w))
        if top > bound:
            return False
        if float(bound - top) * 0.999999 > bend * step * step / 8:
            continue
        lu, lw = math.hypot(*u), math.hypot(*w)
        middle = (round(1e7 * (u[0] / lu + w[0] / lw)), round(1e7 * (u[1] / lu + w[1] / lw)))
        assert u[0] * middle[1] - u[1] * middle[0] > 0 and middle[0] * w[1] - middle[1] * w[0] > 0
        todo += [(u, middle), (middle, w)]
        if len(value) > 20000:
            raise RuntimeError('too many angles')
    return len(value)


# ---------------------------------------------------------------- regular polygons
def blow(z):
    return z / math.sin(z)


def value_translations(m):
    x = math.pi / m
    k = 4 / math.pi
    return 1 + k * (blow(2 * x) if m % 4 == 0 else blow(x) if m % 4 == 2 else blow(2 * x) * math.cos(x / 2) ** 3)


def value_points(m):
    if m % 2 == 0:
        return value_translations(m)
    x = math.pi / m
    s = 1 if m % 4 == 3 else -1
    return 1 + 4 / math.pi * (blow(2 * x) * math.cos(x / 2) * (1 + s * math.sin(x / 2) / 2) - s * x / 4)


def value_lines(m):
    x = math.pi / m
    if m % 4 == 2:
        return 1 + 4 / math.pi * blow(2 * x) * math.cos(x / 2) ** 2
    return value_points(m)


SCALE = 10 ** 9


def corner_points(m, factors=None):
    """The regular m-gon with the radius 10^9, coordinates rounded to whole numbers, so that the hulls are found without
    rounding. Some corners can be moved by a factor."""
    f = factors or {}
    return [(round(SCALE * f.get(i, 1) * math.cos(2 * math.pi * i / m)), round(SCALE * f.get(i, 1) * math.sin(2 * math.pi * i / m)))
            for i in range(m)]


def direction(t):
    return round(10 ** 7 * math.cos(t)), round(10 ** 7 * math.sin(t))


def check_regular():
    for m in range(3, 27):
        V = corner_points(m)
        assert abs(by_points(V) - value_points(m)) < 1e-7
        if m < 14:
            assert abs(by_translations(V) - value_translations(m)) < 1e-7
        grid = 24                                                          # by symmetry one sector is enough
        top = max(mirrored(V, *direction(2 * math.pi * i / m / grid)) for i in range(grid + 1))
        assert value_lines(m) - 1e-4 < top < value_lines(m) + 1e-7, m
    print('regular polygons, m = 3 to 26: formulas, hulls and a grid of angles agree')


def check_pulled(m):
    """4 divides m: the corners 0 and m/2 of the regular m-gon are pulled out, m/4 and 3m/4 are pushed in."""
    s = math.sin(2 * math.pi / m)
    f = 1 / math.cos(math.pi / m) ** 2
    V = corner_points(m, {0: f, m // 2: f, m // 4: 1 / f, 3 * m // 4: 1 / f})
    assert len(wrap(V)) == m
    both = max(math.hypot(*a) * math.hypot(*b) + a[0] * b[1] - a[1] * b[0] for a in V for b in V) / SCALE ** 2
    size = double_area(V) / SCALE ** 2
    assert both < 2 + 1e-7 and abs(size - (m * s + 4 * s * (f + 1 / f - 2))) < 1e-7
    bound = 1 + 4 * both / size
    assert bound < value_translations(m) - 1e-9 and value_translations(m) == value_points(m) == value_lines(m)
    if m < 30:
        assert by_points(V) < bound + 1e-7 and all(mirrored(V, *direction(i / 20)) < bound + 1e-7 for i in range(126))


def check_all_m(last, found):
    needed = []
    for m in range(8, 101, 4):
        check_pulled(m)
    for m in range(7, last + 1, 2):
        few = max(k for k in range(m - 4, m) if k % 4 == 2)
        rows = (('translations', value_translations(few), value_translations(m)), ('points', value_points(few), value_points(m)),
                ('lines', value_lines(few), value_lines(m)))
        for kind, small, large in rows:
            if small > large - 1e-12:
                assert found[m, kind] < large - 1e-6, (m, kind)
                needed.append((m, kind))
    assert needed == [(9, 'translations')] + [(m, 'lines') for m in (9, 13, 17, 21, 25)]
    print('Theorem 1.1: multiples of 4 up to 100, odd m up to %d; polygons from the file are needed for %s' % (last, needed))


# ---------------------------------------------------------------- hexagons
def share(V):
    """Largest part of the hexagon V that four of its vertices span."""
    return max(ratio(double_area(list(Q)), double_area(V)) for Q in itertools.combinations(V, 4))


def check_hexagons(rng, count):
    least = 1
    for number in range(count):
        a, b, c, d, e, f = (Fraction(rng.randint(1, 60), rng.randint(1, 60)) for _ in range(6))
        meet = number % 2                                                  # 1: the three long diagonals have a common point
        if meet:
            V = [(-a, 0), (0, -b), (c, -c), (d, 0), (0, e), (-f, f)]
            size = a * b + b * c + c * d + d * e + e * f + f * a
        else:
            V = [(-a, 0), (0, -b), (1 + c, -c), (1 + d, 0), (0, 1 + e), (-f, 1 + f)]
            size = 1 + a + b + c + d + e + f + a * b + b * c + c * d + d * e + e * f + f * a
        if not convex(V):
            continue
        assert double_area(V) == size
        s = share(V)
        assert s > Fraction(2, 3) or (meet and a == b == c == d == e == f)
        least = min(least, s)
    # try to go below 2/3 by random steps
    for _ in range(4):
        V = [(math.cos(t), math.sin(t)) for t in sorted(rng.uniform(0, 2 * math.pi) for _ in range(6))]
        now, h = share(V), 0.2
        for _ in range(2500):
            U = [(x + h * rng.gauss(0, 1), y + h * rng.gauss(0, 1)) for x, y in V]
            if convex(U) and share(U) < now:
                V, now, h = U, share(U), h * 1.5
            else:
                h = max(h * 0.98, 1e-9)
        assert now > 2 / 3 - 1e-9
        least = min(least, now)
    print('hexagons: least share of the best four vertices %.6f' % least)


def check_grid(n):
    """The last case of the proof of Lemma 5.2: hexagon a1 b a2 c a3 a4 with the coordinates of the paper, all multiples of 1/n.
    The conditions say that b and c lie in their triangles and that no quadrilateral is larger than a1a2a3a4.
    Then the two outer triangles have together at most half of the area of a1a2a3a4."""
    N = n * n
    tested, equal = 0, []
    for p in range(n // 2, n):
        s = n - p
        for q in range(n // 2, n):
            for x in range(p + 1):
                for y in range(q + 1):
                    e = p * y + q * x - p * q
                    if e < 0 or e > n * min(n - q, s):
                        continue
                    for z in range(s + 1):
                        for v in range(q + 1):
                            e1 = s * v + q * z - s * q
                            if e1 < 0 or e1 > n * min(n - q, p):
                                continue
                            if (p + z) * y + (s + x) * v > N or (p + z) * (n - q + y) + x * v > N or (s + x) * (n - q + v) + y * z > N:
                                continue
                            tested += 1
                            assert 2 * (e + e1) <= N
                            if 2 * (e + e1) == N:
                                equal.append((p, q, x, y, z, v))
    h = n // 2
    assert equal == [(h, 3 * n // 4, h, h, h, h)]
    print('last case of the hexagon lemma: %d grid points with step 1/%d, equality only for the affine regular hexagon' % (tested, n))


# ---------------------------------------------------------------- the rest
def check_others(rng):
    # Lemma 5.1, point reflections are at least as good as translations
    for _ in range(150):
        V = wrap([(rng.randint(-40, 40), rng.randint(-40, 40)) for _ in range(rng.randint(5, 9))])
        if len(V) > 2:
            assert by_points(V) >= by_translations(V)
    # Section 7: pentagons
    golden = (5 - math.sqrt(5)) / 10
    done = 0
    while done < 300:
        V = wrap([(rng.randint(-40, 40), rng.randint(-40, 40)) for _ in range(6)])
        if len(V) != 5:
            continue
        done += 1
        ears = [turn(V[i - 2], V[i - 1], V[i]) for i in range(5)]
        assert max(ears) > golden * double_area(V)
        assert by_points(V) > 3 - 1 / math.sqrt(5)
    assert abs(value_points(5) - (3 - 1 / math.sqrt(5))) < 1e-12
    # Theorem 1.3: symmetric polygons with 6 and 10 vertices, random steps downward from random starts
    for m in (6, 10):
        for _ in range(3):
            half = [(math.cos(t), math.sin(t)) for t in sorted(rng.uniform(0, math.pi) for _ in range(m // 2))]

            def number(H):
                V = H + [(-x, -y) for x, y in H]
                size = double_area(V)
                return 1 + 8 * max(abs(a[0] * b[1] - a[1] * b[0]) for a in H for b in H) / size if size > 0.01 else 99
            now, h = number(half), 0.1
            for _ in range(4000):
                new = [(x + h * rng.gauss(0, 1), y + h * rng.gauss(0, 1)) for x, y in half]
                v = number(new)
                if v < now:
                    half, now, h = new, v, h * 1.5
                else:
                    h = max(h * 0.98, 1e-9)
                assert v > value_translations(m) - 1e-9 or not convex(new + [(-x, -y) for x, y in new])
    print('Lemma 5.1, Section 7 and Theorem 1.3: random tests')


def main():
    begin = time.time()
    rng = random.Random(6164)
    data = json.loads((Path(__file__).resolve().parent / 'polygons.json').read_text(encoding='utf-8'))
    found = {}
    for entry in data['polygons']:
        V = [tuple(v) for v in entry['vertices']]
        m = len(V)
        assert all(isinstance(c, int) for v in V for c in v) and len(wrap(V)) == m and double_area(V) == double_area(wrap(V))
        for kind, value in (('translations', by_translations), ('points', by_points)):
            if kind in entry:
                assert value(V) == Fraction(entry[kind]), entry['name']
                found[m, kind] = min(found.get((m, kind), 9), Fraction(entry[kind]))
            if kind + ' at most' in entry:
                bound = Fraction(entry[kind + ' at most'])
                assert value(V) <= bound, entry['name']
                found[m, kind] = min(found.get((m, kind), 9), bound)
        if 'lines at most' in entry:
            bound = Fraction(entry['lines at most']) + Fraction(1, 10 ** 6)
            angles = lines_below(V, bound)
            assert angles, entry['name']
            found[m, 'lines'] = min(found.get((m, 'lines'), 9), bound)
            print('  %-22s no line above %.6f (%d angles)' % (entry['name'], bound, angles))
    print('%d polygons of the file, exact' % len(data['polygons']))
    check_regular()
    check_all_m(2500, found)
    check_hexagons(rng, 3000)
    check_grid(24)
    check_others(rng)
    print('%.0f seconds' % (time.time() - begin))
    print('CONFIRMED')


if __name__ == '__main__':
    sys.exit(main())
