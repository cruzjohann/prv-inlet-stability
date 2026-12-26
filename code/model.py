"""Dimensionless model of a direct spring-operated relief valve on a straight inlet pipe
(scaling and 2J3 liquid-service data after Hos et al., 2017).

Time is scaled by 1/omega_v, lift by x_ref = A_s p_b / k, pressure by p_b = 1 bar, flow by m_cap.
d      = dimensionless spring precompression
mu*sg  = flow coefficient group: q = mu*sg * y * sqrt(p)
Z      = pipe wave impedance = a * m_cap / (A_p * p_b), from the pipe bore
ALPHA  = Z * mu
gamma  = L / Lref (wave travel time), Lref = a / omega_v
"""
import numpy as np
from scipy.optimize import brentq

try:
    from numba import njit          # optional, makes the nonlinear runs about 100 times faster
except ImportError:
    def njit(f):
        return f

# 2J3 valve, water (Hos et al., 2017, Table 3)
K, M = 101.6e3, 1.44                # spring rate N/m, moving mass kg
A_SOUND, DP = 890.0, 0.0525         # speed of sound m/s, pipe bore m
M_CAP, PB = 60.9, 1.0e5             # reference flow kg/s, reference pressure Pa
OMEGA_V = np.sqrt(K / M)            # 265.6 rad/s
F_V = OMEGA_V / (2 * np.pi)         # 42.3 Hz

d, mu, sg = 7.28, 0.0121, 2.93
YMAX = 9.3                          # maximum lift / x_ref
LREF = A_SOUND / OMEGA_V            # 3.35 m
Z_PIPE = A_SOUND * M_CAP / (np.pi * DP**2 / 4 * PB)     # 250.4
ALPHA = Z_PIPE * mu                 # 3.03


def steady(q):
    """Steady lift y1 and valve pressure y3 for dimensionless flow q."""
    y1 = brentq(lambda y: mu * sg * y * np.sqrt(y + d) - q, 1e-12, 1e3)
    return y1, y1 + d


@njit
def _march(y, y3e, q, Z, ms, dd, dt, nt, N, beta, kap, r, ymax):
    p = np.full(N + 1, y3e); qq = np.full(N + 1, q); pr = y3e
    pn = p.copy(); qn = qq.copy()
    v = 0.0
    out = np.empty((nt, 4))
    for n in range(nt):
        for i in range(1, N):
            pn[i] = 0.5 * (p[i-1] + p[i+1]) + 0.5 * Z * (qq[i-1] - qq[i+1])
            qn[i] = 0.5 * (qq[i-1] + qq[i+1]) + (p[i-1] - p[i+1]) / (2 * Z)
        Cm = p[1] - Z * qq[1]; pn[0] = pr; qn[0] = (pr - Cm) / Z
        pr += dt * beta * (q - qn[0])
        Cp = p[N-1] + Z * qq[N-1]
        yo = max(y, 0.0); a = Z * ms * yo
        if Cp <= 0:
            pn[N] = Cp; qn[N] = 0.0
        else:
            s = (-a + np.sqrt(a * a + 4 * Cp)) / 2
            pn[N] = s * s; qn[N] = ms * yo * s
        p, pn = pn, p
        qq, qn = qn, qq
        acc = -kap * v - (y + dd) + p[N]
        if y <= 0 and acc <= 0 and v <= 0:
            y = 0.0; v = 0.0
        else:
            v += dt * acc; y += dt * v
            if y < 0:
                y = 0.0; v = -r * v
            if y > ymax:
                y = ymax; v = -r * v
        out[n, 0] = n * dt; out[n, 1] = y; out[n, 2] = v; out[n, 3] = p[N]
    return out


def run(q, L, kick=0.0, T=600.0, N=40, beta=0.0, alpha=ALPHA, kap=0.0, r=0.8, ymax=YMAX, Lref=LREF):
    """Nonlinear run: vessel (compliance beta), method-of-characteristics pipe (N reaches),
    valve with seat and lift stop (restitution r) and disc damping kap.
    Starts at steady flow with the disc pushed open by `kick` x max lift.
    Returns array of (t, lift y, velocity v, pressure at the valve p)."""
    y1e, y3e = steady(q)
    dt = L / Lref / N
    return _march(y1e + kick * ymax, y3e, q, alpha / mu, mu * sg, d, dt, int(T / dt), N,
                  beta, kap, r, ymax)
