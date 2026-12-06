"""Polyhedral case: each lower facet of the lifted vertices is z = c + be p + al q; check c == c_lo(al, be)
(the facet is a supporting plane of the envelope) and report how large the slopes get."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
import sys
sys.path.insert(0, ROOT)
import numpy as np
exec(open(os.path.join(HERE, "full_envelope.py")).read().split("rng =")[0])
rng = np.random.default_rng(3); worst = 0; maxslope = 0
for t in range(200):
    n = int(rng.choice([3, 5, 8])); a = rng.uniform(-1, 1, n); b = -np.sign(a)*np.abs(rng.uniform(-1, 1, n))
    x0, y0 = rng.uniform(-2, 2, 2); V = vertices(a, b); sg = _sorted_generators(zip(a, b))
    F = lower_hull(np.column_stack([V, (x0+V[:, 0])*(y0+V[:, 1])]))
    assert len(F) == len(V) - 2
    for f in F:
        be, al, c = -f[0]/f[2], -f[1]/f[2], -f[3]/f[2]
        worst = max(worst, abs(c - c_bounds(sg, x0, 0, y0, 0, al, be)[0])); maxslope = max(maxslope, abs(al), abs(be))
print("200 cases: facets = 2m-2 always; max |facet constant - c_lo| = %.1e; max |slope| = %.0f" % (worst, maxslope))
