"""GT-RADGEO (plan "brane theory and M-theory", BR1): the Ricci tensor and scalar of metrics with rational powers
(H^(-1/2), H^(1/3), sqrt(1 - x^2)) by SymPy 1.14, exactly, then evaluated by mpmath to 30 digits at a rational point,
for pq_geometry over pq_radfun. Writes test/fixtures/gt_radical_geometry.json.

    docker run --rm -u $(id -u):$(id -g) -v "$PWD":/w -w /w --entrypoint python pqcf-oracle test/oracle/gt_radical_geometry.py
"""
import json
import pathlib

import sympy as sp

t, r, x, ph, y, k, a = sp.symbols("t r x ph y k a")
R = sp.Rational
POINT = {k: R(2, 3), r: R(7, 5), x: R(1, 3), a: R(1, 2)}
H2 = 1 + k / r**2
H6 = 1 + k / r**6

# (name, coordinates, metric rows): the same metrics are written as expressions in test/pq_geometry_tests.erl
CASES = [
    ("brane4", [t, r, x, ph],
     sp.diag(-H2**R(-1, 2), H2**R(1, 2), H2**R(1, 2) * r**2 / (1 - x**2), H2**R(1, 2) * r**2 * (1 - x**2))),
    ("cube_roots", [t, y, r, ph],
     sp.diag(-H6**R(-2, 3), H6**R(-2, 3), H6**R(1, 3), H6**R(1, 3) * r**2)),
    ("sqrt_sphere", [r, x, ph],
     sp.diag(1, r**2 * (1 - x**2)**R(1, 2), r**2 * (1 - x**2)**R(3, 2))),
    ("off_diagonal", [t, r, ph],
     sp.Matrix([[-H2**R(1, 3), 0, a * r * H2**R(1, 3)],
                [0, H2**R(-2, 3), 0],
                [a * r * H2**R(1, 3), 0, r**2 * H2**R(1, 3)]])),
]


def ricci(g, xs):
    n = len(xs)
    gi = g.inv()
    gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], xs[m]) + sp.diff(g[l, m], xs[j]) - sp.diff(g[j, m], xs[l]))
                             for l in range(n)) / 2) for m in range(n)] for j in range(n)] for i in range(n)]
    ric = sp.zeros(n, n)
    for b in range(n):
        for d in range(n):
            ric[b, d] = sum(sp.diff(gam[a_][d][b], xs[a_]) - sp.diff(gam[a_][a_][b], xs[d])
                            + sum(gam[a_][a_][e] * gam[e][d][b] - gam[a_][d][e] * gam[e][a_][b] for e in range(n))
                            for a_ in range(n))
    scal = sum(gi[b, d] * ric[b, d] for b in range(n) for d in range(n))
    return ric, scal


out = {"point": {str(s): [v.p, v.q] for s, v in POINT.items()}, "cases": []}
for name, xs, g in CASES:
    ric, scal = ricci(g, xs)
    ev = lambda e: sp.N(e.subs(POINT), 30)
    out["cases"].append({"name": name,
                         "ricci": [[str(ev(ric[i, j])) for j in range(len(xs))] for i in range(len(xs))],
                         "scalar": str(ev(scal))})
pathlib.Path("test/fixtures/gt_radical_geometry.json").write_text(json.dumps(out, indent=1) + "\n")
print("wrote", len(out["cases"]), "cases")
