"""Convex envelope of (x0+p)(y0+q) over the zonotope Z = {(a.e, b.e): e in [-1,1]^n} as the lower convex
hull of the lifted boundary of Z; compared with the dual oracle max_{al,be} L_{al,be}(p,q)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
import sys, math
sys.path.insert(0, ROOT)
import numpy as np
from scipy.spatial import ConvexHull
exec(open(os.path.join(HERE, "mccormick_raf.py")).read().split("random.seed")[0])

def vertices(a, b):
    g, su, sv = _sorted_generators(zip(a, b))
    P = [np.array([-su, -sv])]
    for s in (2, -2):
        for gu, gv in g: P.append(P[-1] + s*np.array([gu, gv]))
    return np.array(P[:-1])                      # 2m vertices, counter-clockwise

def lower_hull(pts3):
    H = ConvexHull(pts3)
    return [eq for eq in H.equations if eq[2] < -1e-12]   # facets with outward normal pointing down

def env_from_hull(F, p, q):                      # plane: n.x + d = 0  ->  z = -(n0 p + n1 q + d)/n2
    return max(-(f[0]*p + f[1]*q + f[3])/f[2] for f in F)

rng = np.random.default_rng(3)
for case in ("all a_i b_i <= 0 (polyhedral)", "mixed signs"):
    errs, nfac = [], []
    for t in range(20):
        n = int(rng.choice([3, 5, 8])); a = rng.uniform(-1, 1, n); b = rng.uniform(-1, 1, n)
        if case.startswith("all"): b = -np.sign(a)*np.abs(b)
        x0, y0 = rng.uniform(-2, 2, 2); f = lambda p, q: (x0+p)*(y0+q)
        V = vertices(a, b)
        if case.startswith("all"):
            pts = V
        else:                                    # sample every edge densely (convex edges matter)
            W = np.vstack([V, V[:1]]); pts = np.vstack([W[i] + s*(W[i+1]-W[i]) for i in range(len(V)) for s in np.linspace(0, 1, 400, endpoint=False)])
        F = lower_hull(np.column_stack([pts, f(pts[:, 0], pts[:, 1])]))
        nfac.append((len(V), len(F)))
        sg = _sorted_generators(zip(a, b)); R = 3*(abs(x0)+abs(y0)+np.abs(a).sum()+np.abs(b).sum())
        for _ in range(15):
            e = rng.uniform(-1, 1, n); p, q = a@e, b@e
            errs.append(env_from_hull(F, p, q) - envelope_at(sg, x0, 0, y0, 0, p, q, R)); assert env_from_hull(F,p,q) <= f(p,q)+1e-9
    print(case, "| hull - dual in [%.1e, %.1e]" % (min(errs), max(errs)), "| (vertices, lower facets):", nfac[:8])
