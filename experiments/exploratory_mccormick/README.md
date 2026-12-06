# Exploration (discarded): McCormick-like bounds and optimal slope for the RAF product

These scripts are not part of the paper. They test whether the product E can be improved by
bounds with slopes other than the centre slope `x0 b + y0 a`. The conclusion was negative and
the line was dropped (December 2026). Extra requirement: `scipy`.

## Main observation

For any slope `(alpha, beta)` the exact constant of the bound
`u v >= c + beta a.e + alpha b.e` comes from the same zonotope walk as E, because, with
`ex = s1`, `ey = s2`, `A = x0 + xr s1` and `B = y0 + yr s2`,
`u v - beta p - alpha q = (p + A - alpha)(q + B - beta) + const`. After a single sort each slope
costs O(n) (`c_bounds` in `mccormick_raf.py`).

## Results

| Script | What it checks | Result |
|---|---|---|
| `check_c2.py` | `c_bounds` against sampling | agree |
| `minimax_slope.py` | does the centre slope minimise the residual width? | yes without error terms (convexity + symmetry e -> -e); with `xr, yr > 0`, no: the optimal slope is 8% narrower on average, up to 19.5% |
| `mccormick_raf.py` | mean gap `g - L` at random points | E 3.12; plain McCormick 4.72; E + 2 McCormick slopes with exact constants 2.97; envelope 2.56 (slope search bounded, so an upper bound on the envelope's gap) |
| `full_envelope.py`, `facet_check.py` | convex envelope of `XY` over the zonotope | lower convex hull of the lifted boundary; if every `a_i b_i <= 0` it is the max of `2m - 2` planes (McCormick is m = 2), with slopes up to ~2400; with mixed signs it has curved pieces |
| `optslope.py` | product O (width-optimal slope) against E | single products (Table 1 protocol): up to 28% narrower, but only 0.2% at n = 50; SH functions: equal or worse (Leon 24 -> 37%, Rosenbrock 32 -> 42%); random nested expressions: final range 3-10% wider on average |

Both envelopes are polyhedral only when every `a_i b_i = 0`, that is, when X and Y share no
noise symbol, which is the McCormick case.

Why O fails: it narrows the residual by moving the linear part away from the first-order term,
which loses the correlations that later operations exploit.

Run from the root of the repository, for example `python experiments/exploratory_mccormick/optslope.py`.
