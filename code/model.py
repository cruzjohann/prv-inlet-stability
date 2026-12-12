"""Dimensionless model of a direct spring-operated relief valve on a straight inlet pipe
(scaling and 2J3 parameters after Hos et al., 2016, liquid service).

Time is scaled by 1/omega_v, lift by a reference length, pressure by a reference pressure.
d  = dimensionless spring precompression, mu*sg = flow coefficient group,
alpha/mu = pipe impedance, gamma = L / Lref (wave travel time), Lref = a / omega_v = 3.35 m.
"""
import numpy as np
from scipy.optimize import brentq

d, mu, sg = 7.28, 0.0121, 2.93     # 2J3 values
ALPHA, YMAX, LREF = 8.92, 9.3, 3.35


def steady(q):
    """Steady lift y1 and valve pressure y3 for dimensionless flow q."""
    y1 = brentq(lambda y: mu * sg * y * np.sqrt(y + d) - q, 1e-12, 1e3)
    return y1, y1 + d


def run(q, L, kick=0.0, T=600.0, N=40, beta=0.0, alpha=ALPHA, kap=0.0, r=0.8, ymax=YMAX, Lref=LREF):
    """Nonlinear run: vessel (compliance beta), method-of-characteristics pipe (N reaches),
    valve with seat and lift stop (restitution r) and disc damping kap.
    Starts at steady flow with the disc pushed open by `kick` x max lift.
    Returns array of (t, lift y, velocity v)."""
    gam = L / Lref; Z = alpha / mu; dt = gam / N
    y1e, y3e = steady(q)
    p = np.full(N + 1, y3e); qq = np.full(N + 1, q); pr = y3e
    y = y1e + kick * ymax; v = 0.0
    nt = int(T / dt); out = np.empty((nt, 3))
    for n in range(nt):
        pn = p.copy(); qn = qq.copy()
        pn[1:-1] = 0.5 * (p[:-2] + p[2:]) + 0.5 * Z * (qq[:-2] - qq[2:])
        qn[1:-1] = 0.5 * (qq[:-2] + qq[2:]) + (p[:-2] - p[2:]) / (2 * Z)
        Cm = p[1] - Z * qq[1]; pn[0] = pr; qn[0] = (pr - Cm) / Z
        pr += dt * beta * (q - qn[0])
        Cp = p[-2] + Z * qq[-2]; a = Z * mu * sg * max(y, 0.0)
        if Cp <= 0:
            pn[-1] = Cp; qn[-1] = 0.0
        else:
            sq = (-a + np.sqrt(a * a + 4 * Cp)) / 2; pn[-1] = sq * sq; qn[-1] = mu * sg * max(y, 0.0) * sq
        p, qq = pn, qn
        acc = -kap * v - (y + d) + p[-1]
        if y <= 0 and acc <= 0 and v <= 0:
            y = 0.0; v = 0.0
        else:
            v += dt * acc; y += dt * v
            if y < 0: y = 0.0; v = -r * v
            if y > ymax: y = ymax; v = -r * v
        out[n] = (n * dt, y, v)
    return out
