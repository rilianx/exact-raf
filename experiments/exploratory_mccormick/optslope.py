"""Product O: the slope (alpha, beta) of the RAF product chosen to minimise the residual width,
with exact bounds for that slope (same zonotope walk as E). Compared with E in
 (A) single random products (protocol of Table 1), (B) the SH test functions (Table 2), (C) random nested expressions."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
import sys, os, json, random, math, time
sys.path[:0] = [ROOT, os.path.join(ROOT, "experiments")]
import numpy as np
from scipy.optimize import minimize
import raf.forms as F
from raf import set_box, raf_variables, set_product, set_square, RAFForm

def c_bounds(sg, x0, xr, y0, yr, al, be):
    lo, hi = math.inf, -math.inf
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            A, B = x0 + xr*s1, y0 + yr*s2
            k = A*B - (A-al)*(B-be)
            l, h = F._uv_range_sorted(sg, A-al, B-be)
            lo, hi = min(lo, l+k), max(hi, h+k)
    return lo, hi

def mul_opt(v, w):
    x0, a, xr, m = F._noise(v); y0, b, yr, _ = F._noise(w)
    if xr == 0 and yr == 0:                      # centre slope is optimal (symmetry)
        return F.mul_exact(v, w)
    sg = F._sorted_generators(zip(a, b))
    wid = lambda z: (lambda t: t[1]-t[0])(c_bounds(sg, x0, xr, y0, yr, z[0], z[1]))
    S = 1e-3 + abs(x0) + abs(y0) + sum(map(abs, a)) + sum(map(abs, b)) + xr + yr
    z0 = np.array([x0, y0]); best = z0
    r = minimize(wid, z0, method="Nelder-Mead",
                 options=dict(xatol=1e-10*S, fatol=1e-12*S*S, initial_simplex=[z0, z0+[.1*S, 0], z0+[0, .1*S]], maxiter=2000))
    if r.fun < wid(z0): best = r.x
    al, be = best
    lo, hi = c_bounds(sg, x0, xr, y0, yr, al, be)
    slopes = [be*p + al*q for p, q in zip(v.slopes, w.slopes)]
    c = -sum(s*mi for s, mi in zip(slopes, m))
    return RAFForm(slopes, c + lo, c + hi)

F.PRODUCTS["opt"] = mul_opt

# ---------------- (A) single products, Table 1 protocol ----------------
from random_products import rand_form
random.seed(2024)
print("(A) single products: mean / min width_O / width_E   (500 pairs)")
print("  n   rho   mean    min   frac<0.999")
for n in (2, 5, 10, 20, 50):
    set_box([(-1.0, 1.0)]*n)
    for rho in (0.0, 0.1, 1.0):
        pairs = [(rand_form(n, rho), rand_form(n, rho)) for _ in range(500)]
        ratio = np.array([mul_opt(v, w).residual_width() / F.mul_exact(v, w).residual_width() for v, w in pairs])
        print(f"{n:3d} {rho:5.1f} {ratio.mean():7.4f} {ratio.min():6.4f}   {np.mean(ratio < .999):.2f}")

# ---------------- (B) SH test functions ----------------
from sh_benchmark import FUNCTIONS
true = {d["function"]: d["true_range"] for d in json.load(open(os.path.join(ROOT, "results", "sh_benchmark.json")))}
over = lambda r, t: (1 - (t[1]-t[0]) / (r[1]-r[0])) * 100
print("\n(B) SH functions, overestimation % (E | O), powers as products and as Chebyshev")
for name, n, (lo, hi), expr in FUNCTIONS:
    row = []
    for sq in ("product", "chebyshev"):
        set_square(sq)
        for rule in ("exact", "opt"):
            set_box([(float(lo), float(hi))]*n); set_product(rule)
            env = {f"x{i+1}": x for i, x in enumerate(raf_variables())}
            row.append(over(eval(expr.replace("^", "**"), {}, env).get_range(), true[name]))
    print(f"  {name:22s} {row[0]:7.2f} {row[1]:7.2f} | {row[2]:7.2f} {row[3]:7.2f}")
set_square("chebyshev")

# ---------------- (C) random nested expressions ----------------
def rand_expr(d, n):
    if d == 0:
        return f"({random.gauss(0, 2):.3f} + " + " + ".join(f"{random.gauss(0,1):.3f}*x{i+1}" for i in range(n)) + ")"
    op = random.random()
    if op < 0.6:  return f"({rand_expr(d-1, n)} * {rand_expr(d-1, n)})"
    return f"({rand_expr(d-1, n)} + {rand_expr(d-1, n)})"

print("\n(C) random nested expressions on [-1,1]^n: width of the final range, O / E")
print("  n depth  mean    min    max   frac<0.999  frac>1.001")
random.seed(7)
for n in (2, 5, 10):
    set_box([(-1.0, 1.0)]*n)
    for d in (2, 3, 4):
        rs = []
        for _ in range(100):
            e = rand_expr(d, n); w = {}
            for rule in ("exact", "opt"):
                set_product(rule); env = {f"x{i+1}": x for i, x in enumerate(raf_variables())}
                lo_, hi_ = eval(e, {}, env).get_range(); w[rule] = hi_ - lo_
            rs.append(w["opt"] / w["exact"])
        rs = np.array(rs)
        print(f"{n:3d} {d:4d} {rs.mean():7.4f} {rs.min():6.4f} {rs.max():6.4f}   {np.mean(rs<.999):.2f}       {np.mean(rs>1.001):.2f}")
