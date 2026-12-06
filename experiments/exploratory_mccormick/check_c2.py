import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
import sys, itertools
sys.path.insert(0, ROOT)
import numpy as np
exec(open(os.path.join(HERE, "mccormick_raf.py")).read().split("random.seed")[0])
np.random.seed(5)
for t in range(6):
    n = 3; a, b = np.random.uniform(-1, 1, (2, n)); x0, y0, al, be = np.random.uniform(-3, 3, 4); xr, yr = np.random.uniform(0, .5, 2)
    if t % 2: al, be = x0, y0
    lo, hi = c_bounds(_sorted_generators(zip(a, b)), x0, xr, y0, yr, al, be)
    E = np.random.uniform(-1, 1, (200000, n+2)); E = np.sign(E)*np.minimum(1, 1.3*np.abs(E))
    p, q = E[:, :n]@a, E[:, :n]@b
    v = (x0+p+xr*E[:, n])*(y0+q+yr*E[:, n+1]) - be*p - al*q
    print("walk [%.4f, %.4f]  sample [%.4f, %.4f]" % (lo, hi, v.min(), v.max()))
