import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
import sys, math, random
sys.path.insert(0, ROOT)
import numpy as np
from raf.forms import _sorted_generators
exec(open(os.path.join(HERE, "mccormick_raf.py")).read().split("random.seed")[0])
def golden_min(f, a, b, it=60): return -golden_max(lambda t: -f(t), a, b, it)
np.random.seed(2); ratios = {0: [], 1: []}
for t in range(400):
    n = np.random.choice([2, 4, 8]); a, b = np.random.uniform(-1, 1, (2, n))
    x0, y0 = np.random.uniform(-2, 2, 2); err = t % 2
    xr, yr = (np.random.uniform(0, .5, 2) if err else (0., 0.))
    sg = _sorted_generators(zip(a, b))
    w = lambda al, be: (lambda u: u[1]-u[0])(c_bounds(sg, x0, xr, y0, yr, al, be))
    R = 3*(abs(x0)+abs(y0)+np.abs(a).sum()+np.abs(b).sum())
    wopt = golden_min(lambda be: golden_min(lambda al: w(al, be), -R, R), -R, R)
    ratios[err].append(wopt / w(x0, y0))
for k, v in ratios.items():
    v = np.array(v); print("errors" if k else "no errors", "min-width / width_E: mean %.4f  min %.4f  frac<0.999: %.2f" % (v.mean(), v.min(), (v < .999).mean()))
