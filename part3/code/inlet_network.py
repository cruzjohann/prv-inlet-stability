"""Inlet lines with reducers and closed branches: closed-end pipe frequencies, equivalent length,
poles of the linear system and a nonlinear time-domain check. Uses the valve model of ../../code/model.py.

A layout is a list of segments from the vessel to the valve, each (gamma, area):
gamma = length / Lref, area = flow area divided by the area of the reference pipe (the pipe at the valve).
A closed branch is (joint, gamma, area): joint 0 is the end of the first segment, and so on.
No friction, no disc damping, constant vessel pressure.
"""
import cmath, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code"))
from model import d, mu, sg, YMAX, LREF, Z_PIPE, njit
from poles_and_routh import q, gc, yb, pb, S

MS = mu * sg
ONSET = np.sqrt(3 + 2 * S)                      # onset frequency / valve natural frequency


def susceptance(w, segs, dead=None):
    """Imaginary part of the pipe admittance seen by the valve (times -1), per unit reference pipe."""
    x = np.zeros_like(w)                        # reactance at the vessel: constant pressure
    for j, (g, ar) in enumerate(segs):
        zc = 1 / ar; t = np.tan(w * g)
        x = (x + zc * t) / (1 - x * t / zc)
        if dead is not None and dead[0] == j:
            b = -dead[2] * np.tan(w * dead[1])  # closed branch
            x = 1 / (1 / x + b)
    return 1 / x


def pipe_modes(segs, dead=None, wmax=60.0, n=400001):
    """Natural frequencies of the piping with the valve end closed, divided by omega_v."""
    w = np.linspace(1e-4, wmax, n)
    y = susceptance(w, segs, dead)
    k = np.where((y[:-1] > 0) & (y[1:] <= 0) & (abs(y[:-1]) < 50) & (abs(y[1:]) < 50))[0]
    return w[k] + (w[k + 1] - w[k]) * y[k] / (y[k] - y[k + 1])


def equivalent_length(segs, dead=None):
    """Length of straight pipe with the same lowest closed-end frequency, in units of Lref."""
    return np.pi / (2 * pipe_modes(segs, dead)[0])


def poles(segs, dead=None, Z0=Z_PIPE, rng=(0.2, 6.0), S_=None):
    """Oscillating poles of valve and piping (divided by omega_v), largest growth rate first."""
    y = yb if S_ is None else d / S_
    p = y + d
    A = MS * np.sqrt(p); B = MS * y / (2 * np.sqrt(p))

    def F(s):
        z = 0
        for j, (g, ar) in enumerate(segs):
            zc = Z0 / ar; t = cmath.tanh(s * g)
            z = (z + zc * t) / (1 + z / zc * t)
            if dead is not None and dead[0] == j:
                z = 1 / (1 / z + dead[2] / Z0 * cmath.tanh(s * dead[1]))
        return (s * s + 1) * (1 / z + B) + A

    out = []
    for wi in np.linspace(*rng, 240):
        for re in (-0.25, 0.02):
            s = complex(re, wi); ds = 1
            try:
                for _ in range(60):
                    h = 1e-6
                    ds = F(s) / ((F(s + h) - F(s - h)) / (2 * h)); s -= ds
                    if abs(ds) < 1e-12:
                        break
            except (ZeroDivisionError, OverflowError):
                continue
            if abs(ds) < 1e-10 and rng[0] < s.imag < rng[1] and not any(abs(s - z) < 1e-5 for z in out):
                out.append(s)
    return sorted(out, key=lambda z: -z.real)


@njit
def _march(y, pe, qe, Zs, Ns, dead_j, Zd, Nd, ms, dd, dt, nt, r, ymax):
    M = len(Ns); off = np.zeros(M + 1, np.int64)
    for j in range(M):
        off[j + 1] = off[j] + Ns[j] + 1
    P = np.full(off[M], pe); Q = np.full(off[M], qe); Pn = P.copy(); Qn = Q.copy()
    pd_ = np.full(Nd + 1, pe); qd = np.zeros(Nd + 1); pdn = pd_.copy(); qdn = qd.copy()
    v = 0.0; out = np.empty(nt)
    for n in range(nt):
        for j in range(M):
            a, b, Z = off[j], off[j + 1] - 1, Zs[j]
            for i in range(a + 1, b):
                Pn[i] = 0.5 * (P[i-1] + P[i+1]) + 0.5 * Z * (Q[i-1] - Q[i+1])
                Qn[i] = 0.5 * (Q[i-1] + Q[i+1]) + (P[i-1] - P[i+1]) / (2 * Z)
        for i in range(1, Nd):
            pdn[i] = 0.5 * (pd_[i-1] + pd_[i+1]) + 0.5 * Zd * (qd[i-1] - qd[i+1])
            qdn[i] = 0.5 * (qd[i-1] + qd[i+1]) + (pd_[i-1] - pd_[i+1]) / (2 * Zd)
        Pn[0] = pe; Qn[0] = (pe - (P[1] - Zs[0] * Q[1])) / Zs[0]
        for j in range(M - 1):                  # joints
            b = off[j + 1] - 1; a = off[j + 1]
            Cp = P[b-1] + Zs[j] * Q[b-1]; Cm = P[a+1] - Zs[j+1] * Q[a+1]
            num = Cp / Zs[j] + Cm / Zs[j+1]; den = 1 / Zs[j] + 1 / Zs[j+1]
            if Nd > 0 and dead_j == j:
                Cd = pd_[1] - Zd * qd[1]; num += Cd / Zd; den += 1 / Zd
            pj = num / den
            Pn[b] = pj; Qn[b] = (Cp - pj) / Zs[j]; Pn[a] = pj; Qn[a] = (pj - Cm) / Zs[j+1]
            if Nd > 0 and dead_j == j:
                pdn[0] = pj; qdn[0] = (pj - Cd) / Zd
        if Nd > 0:
            pdn[Nd] = pd_[Nd-1] + Zd * qd[Nd-1]; qdn[Nd] = 0.0
        e = off[M] - 1; Z = Zs[M-1]
        Cp = P[e-1] + Z * Q[e-1]; yo = max(y, 0.0); a_ = Z * ms * yo
        if Cp <= 0:
            Pn[e] = Cp; Qn[e] = 0.0
        else:
            s = (-a_ + np.sqrt(a_ * a_ + 4 * Cp)) / 2; Pn[e] = s * s; Qn[e] = ms * yo * s
        P, Pn = Pn, P; Q, Qn = Qn, Q; pd_, pdn = pdn, pd_; qd, qdn = qdn, qd
        acc = -(y + dd) + P[e]
        if y <= 0 and acc <= 0 and v <= 0:
            y = 0.0; v = 0.0
        else:
            v += dt * acc; y += dt * v
            if y < 0:
                y = 0.0; v = -r * v
            if y > ymax:
                y = ymax; v = -r * v
        out[n] = y
    return out


def simulate(segs, dead=None, kick=0.02, T=1500.0, dt=0.004, Z0=Z_PIPE):
    """Nonlinear run from steady flow with the disc pushed open by `kick` x maximum lift.
    Segment lengths are rounded to whole reaches of length dt. Returns lift against time."""
    Ns = np.array([max(1, round(g / dt)) for g, _ in segs])
    Zs = np.array([Z0 / ar for _, ar in segs])
    j, Zd, Nd = (0, Z0, 0) if dead is None else (dead[0], Z0 / dead[2], max(1, round(dead[1] / dt)))
    return _march(yb + kick * YMAX, pb, q, Zs, Ns, j, Zd, Nd, MS, d, dt, int(T / dt), 0.8, YMAX)


def amplitude(y):
    late = y[int(0.9 * len(y)):]
    return 100 * (late.max() - late.min()) / (2 * YMAX)
