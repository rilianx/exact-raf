"""Lower affine bounds of u*v, u = x0 + a.e + xr ex, v = y0 + b.e + yr ey, e in [-1,1]^n,
of the form  L(e) = c + beta*(a.e) + alpha*(b.e)  (slopes in span{a,b}, as a RAF can keep).
The exact constant c(alpha, beta) is computed with the same zonotope walk as product E."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
import sys, random, math
sys.path.insert(0, ROOT)
import numpy as np
from raf.forms import _sorted_generators, _uv_range_sorted

def c_bounds(sg, x0, xr, y0, yr, alpha, beta):
    """min and max over the box of  u v - beta p - alpha q   (p = a.e, q = b.e)."""
    lo, hi = math.inf, -math.inf
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            A, B = x0 + xr*s1, y0 + yr*s2
            k = A*B - (A-alpha)*(B-beta)
            l, h = _uv_range_sorted(sg, A-alpha, B-beta)
            lo, hi = min(lo, l+k), max(hi, h+k)
    return lo, hi

def golden_max(f, a, b, it=60):
    g = (math.sqrt(5)-1)/2
    c, d = b-g*(b-a), a+g*(b-a); fc, fd = f(c), f(d)
    for _ in range(it):
        if fc > fd: b, d, fd = d, c, fc; c = b-g*(b-a); fc = f(c)
        else: a, c, fc = c, d, fd; d = a+g*(b-a); fd = f(d)
    return max(fc, fd)

def envelope_at(sg, x0, xr, y0, yr, p, q, R):
    """max over slopes of L(e*) = convex-envelope value (restricted to slopes in span{a,b})."""
    f = lambda al, be: c_bounds(sg, x0, xr, y0, yr, al, be)[0] + be*p + al*q
    return golden_max(lambda be: golden_max(lambda al: f(al, be), -R, R, 120), -R, R, 120)

random.seed(1); np.random.seed(1)
rows = []
for trial in range(30):
    n = random.choice([2, 4, 8])
    a = np.random.uniform(-1, 1, n); b = np.random.uniform(-1, 1, n)
    x0, y0 = np.random.uniform(-2, 2, 2)
    xr, yr = (0.0, 0.0) if trial % 2 == 0 else tuple(np.random.uniform(0, .5, 2))
    sg = _sorted_generators(zip(a, b))
    rx, ry = np.abs(a).sum()+xr, np.abs(b).sum()+yr
    xL, xU, yL, yU = x0-rx, x0+rx, y0-ry, y0+ry
    # slopes: E (center) and the two McCormick slopes, constants computed exactly
    S_E = (x0, y0); S_M = [(xL, yL), (xU, yU)]
    cE = c_bounds(sg, x0, xr, y0, yr, *S_E)[0]
    cM = [c_bounds(sg, x0, xr, y0, yr, *s)[0] for s in S_M]
    # check: center slope minimizes the width hi-lo (minimax / Chebyshev)
    w = lambda al, be: (lambda t: t[1]-t[0])(c_bounds(sg, x0, xr, y0, yr, al, be))
    wE = w(*S_E)
    wmin = min(w(x0+dx, y0+dy) for dx in np.linspace(-1,1,21) for dy in np.linspace(-1,1,21))
    # gaps at random points of the box (ex = ey = 0: only the e-part of the product)
    gE = gM = gMc = gEnv = 0.0
    m = 40
    for _ in range(m):
        e = np.random.uniform(-1, 1, n); p, q = a@e, b@e
        g = (x0+p)*(y0+q)
        LE = cE + y0*p + x0*q
        LM = max(c + be*p + al*q for c, (al, be) in zip(cM, S_M))
        LMc = max(xL*(y0+q) + yL*(x0+p) - xL*yL, xU*(y0+q) + yU*(x0+p) - xU*yU)   # plain McCormick
        if xr == 0 and yr == 0: LMc = LMc
        Lenv = envelope_at(sg, x0, xr, y0, yr, p, q, 3*max(rx, ry, abs(x0), abs(y0)))
        for L in (LE, LM, LMc, Lenv): assert L <= g + 1e-7, (L, g)
        LM2 = max(LE, LM)
        gE += g-LE; gM += g-LM2; gMc += g-LMc; gEnv += g-Lenv
    rows.append((n, xr > 0, wE <= wmin + 1e-9, gE/m, gMc/m, gM/m, gEnv/m))

print(" n  err  E_minimax  gap_E  gap_McC  gap_E+2slopes  gap_envelope")
for r in rows: print("%2d  %-5s %-9s %6.3f %7.3f %9.3f %10.3f" % r)
A = np.array([r[3:] for r in rows])
print("mean gap: E %.3f | McCormick %.3f | E+2 exact McCormick slopes %.3f | envelope %.3f" % tuple(A.mean(0)))
print("fraction of E's gap closed: 3 cuts %.0f%%, envelope %.0f%%" % (100*(1-A[:,2].sum()/A[:,0].sum()), 100*(1-A[:,3].sum()/A[:,0].sum())))
