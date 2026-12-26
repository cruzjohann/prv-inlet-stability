"""Poles of the one-mode characteristic polynomial, the Routh table and the QWM check
for the 2J3 valve at 10% of full-lift flow (constant vessel pressure, no disc damping)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import steady, d, mu, sg, Z_PIPE as Z, YMAX, LREF, F_V

ms = mu * sg
qfull = ms * YMAX * np.sqrt(YMAX + d); q = 0.10 * qfull
yb, pb = steady(q); S = d / yb
gc = np.pi / (2 * np.sqrt(3 + 2 * S))          # dimensionless L_crit (QWM)
A = ms * np.sqrt(pb); B = ms * yb / (2 * np.sqrt(pb))


def coefficients(g):
    """a1..a4 of s^4 + a1 s^3 + a2 s^2 + a3 s + a4, divided by omega_v powers."""
    G = 2 * Z / g; b = G * B; E = G * A; wq2 = (np.pi / (2 * g)) ** 2
    return b, wq2 + 1, b + E, wq2


def routh_first_column(a1, a2, a3, a4):
    c1 = (a1 * a2 - a3) / a1
    d1 = (c1 * a3 - a1 * a4) / c1
    return [1.0, a1, c1, d1, a4]


if __name__ == "__main__":
    print(f"f_v = {F_V:.1f} Hz, S = {S:.3f}, onset frequency = {np.sqrt(3 + 2 * S):.3f} f_v, "
          f"L_crit = {gc * LREF:.3f} m")
    for f in (0.8, 1.0, 1.2):
        a = coefficients(f * gc)
        col = routh_first_column(*a)
        poles = np.roots([1, *a])
        nz = [c for c in col if abs(c) > 1e-6]
        ch = sum(np.sign(nz[i]) != np.sign(nz[i + 1]) for i in range(len(nz) - 1))
        note = " (zero entry: a pole pair on the imaginary axis)" if len(nz) < len(col) else ""
        print(f"L/L_crit = {f}: poles {np.round(np.sort_complex(poles), 4)}")
        print(f"   Routh first column {np.round(col, 3)}  sign changes = {ch}{note}")
