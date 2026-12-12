"""Bifurcation sweep with the nonlinear model (article Figure 2 / appendix Figure E2)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import run, steady, d, mu, sg, YMAX
from poles_and_routh import q, gc, yb

Lc = gc * 3.35
kmax = (YMAX - yb) / YMAX
for f in np.round(np.arange(0.70, 1.501, 0.025), 3):
    res = []
    for kick in (0.02, kmax):
        t, y = run(q, f * Lc, kick=kick, T=1500.0).T[:2]
        late = t > 0.75 * t[-1]
        res.append(100 * (y[late].max() - y[late].min()) / (2 * YMAX))
    print(f"L/L_crit = {f:.3f}: amplitude from 2% kick {res[0]:5.1f}%, from full lift {res[1]:5.1f}%")
