"""Bifurcation sweep with the nonlinear model (article Figure 2 / appendix Figure E2).
At each line length: one start with a 2% kick and seven larger starts, up to full lift."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import run, YMAX, LREF
from poles_and_routh import q, gc, yb

Lc = gc * LREF
kmax = (YMAX - yb) / YMAX
LARGE = (0.10, 0.20, 0.35, 0.50, 0.65, 0.80, kmax)
LENGTHS = np.round(np.arange(0.70, 1.501, 0.025), 3)


def amplitude(f, kick, T=3000.0, N=40):
    """Half peak-to-peak lift over the last tenth of the run, % of maximum lift."""
    y = run(q, f * Lc, kick=kick, T=T, N=N)[:, 1]
    late = y[int(0.9 * len(y)):]
    return 100 * (late.max() - late.min()) / (2 * YMAX)


if __name__ == "__main__":
    for f in LENGTHS:
        small = amplitude(f, 0.02)
        large = [amplitude(f, k) for k in LARGE]
        print(f"L/L_crit = {f:.3f}: 2% kick {small:5.1f}%   larger starts "
              + " ".join(f"{x:5.1f}" for x in large))
