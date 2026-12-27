"""GT-ELLIPTIC: complete elliptic integrals and Appell's F1 by mpmath 1.3 at 60 digits, for pq_elliptic's tests
(compared to 48 digits). Writes test/fixtures/gt_elliptic.json.

    docker run --rm -u $(id -u):$(id -g) -v "$PWD":/w -w /w --entrypoint python pqcf-oracle test/oracle/gt_elliptic.py
"""
import json
import pathlib
from fractions import Fraction as Q

import mpmath as m

m.mp.dps = 90
F = lambda q: m.mpf(q.numerator) / q.denominator
h = Q(1, 2)
MS = [Q(0), Q(1, 7), h, Q(99, 100), 1 - Q(1, 10**20), Q(-1, 3), Q(-250)]
NS = [Q(0), Q(1, 3), Q(999, 1000), Q(-1, 5), Q(-7), Q(-10**6)]
F1S = [(h, h, Q(-1), Q(1), Q(7, 10), Q(-2, 5)), (h, -h, Q(-2), Q(1), Q(7, 10), Q(-2, 5)),
       (h, h, Q(-3, 2), Q(1), Q(3, 4), Q(-5, 9)), (h, -h, Q(-1, 2), Q(1), Q(3, 4), Q(-30)),
       (Q(1, 3), Q(2, 5), Q(3, 7), Q(9, 4), Q(1, 5), Q(4, 5)), (Q(1, 3), Q(2, 5), Q(3, 7), Q(9, 4), Q(-3), Q(-8)),
       (Q(5, 2), Q(-4, 3), Q(1, 6), Q(7, 3), Q(-9, 10), Q(17, 20)), (Q(2), Q(1), Q(1), Q(3), Q(1, 2), Q(1, 2)),
       (h, h, h, Q(-1, 3), Q(-1, 4), Q(1, 3)), (Q(1), Q(2), Q(3), Q(4), Q(0), Q(-1, 2))]


def euler_f1(a, b1, b2, c, x, y):
    """Euler's integral, where c > a > 0; the series elsewhere: two methods, neither the one of pq_elliptic for y < -1/2"""
    if c > a > 0:
        a, b1, b2, c, x, y = map(F, (a, b1, b2, c, x, y))
        f = lambda t: t**(a - 1) * (1 - t)**(c - a - 1) * (1 - x * t)**-b1 * (1 - y * t)**-b2
        g = lambda s: 2 * s * f(s * s)                      # t = s^2 near 0, 1 - t = s^2 near 1: exact end points
        k = lambda s: 2 * s * (1 - s * s)**(a - 1) * s**(2 * (c - a - 1)) * (1 - x * (1 - s * s))**-b1 * (1 - y * (1 - s * s))**-b2
        r = m.sqrt(m.mpf(1) / 2)
        return m.gamma(c) / m.gamma(a) / m.gamma(c - a) * (m.quad(g, [0, r / 4, r]) + m.quad(k, [0, r / 4, r]))
    return m.appellf1(*map(F, (a, b1, b2, c, x, y)))


def row(f, args, v):
    return {"f": f, "args": [[q.numerator, q.denominator] for q in args], "value": m.nstr(v, 60, min_fixed=1, max_fixed=0)}


rows = [row("ellipk", [q], m.ellipk(F(q))) for q in MS] + [row("ellipe", [q], m.ellipe(F(q))) for q in MS + [Q(1)]] + \
       [row("ellippi", [n, q], m.ellippi(F(n), F(q))) for n in NS for q in MS if q != 0 and q != MS[4]] + \
       [row("appell_f1", a, euler_f1(*a)) for a in F1S]
out = pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "gt_elliptic.json"
out.write_text(json.dumps({"mpmath": m.__version__, "digits": 60, "values": rows}, indent=1) + "\n")
print(f"{len(rows)} values -> {out}")
