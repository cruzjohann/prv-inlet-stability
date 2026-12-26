"""Effect of pipe friction and an entrance loss on the limit (linear analysis, liquid).
Quasi-steady friction, factor 0.02 in every section, entrance loss of 0.5 velocity heads."""
from scipy.optimize import brentq
from check_rule import *                        # also puts ../../code on the path
from model import DP, M_CAP, PB

RHO = 1000.0; AP = np.pi * DP ** 2 / 4; QFULL = MS * YMAX * np.sqrt(YMAX + d)
C = M_CAP ** 2 / (2 * RHO * AP ** 2 * PB)               # velocity head at unit flow, 2 in pipe


def lift(qf):
    return brentq(lambda y: MS * y * np.sqrt(y + d) - qf * QFULL, 1e-9, 50)


def growth(segs, qf, f, Kin, dead=None):
    """Largest growth rate of the oscillating poles at the flow fraction qf."""
    q0 = qf * QFULL; y0 = lift(qf); p0 = y0 + d
    A = MS * np.sqrt(p0); B = MS * y0 / (2 * np.sqrt(p0))
    def F(s):
        z = 2 * Kin * C / segs[0][1] ** 2 * q0
        for j, (g, ar) in enumerate(segs):
            Z = Z_PIPE / ar; D = DP * np.sqrt(ar); rr = 2 * f * (LREF / D) * C / ar ** 2 * q0 / Z
            n = cmath.sqrt(s * (s + rr)); zc = Z * n / s; t = cmath.tanh(n * g); z = (z + zc * t) / (1 + z / zc * t)
            if dead is not None and dead[0] == j:
                z = 1 / (1 / z + dead[2] / Z_PIPE * cmath.tanh(s * dead[1]))
        return (s * s + 1) * (1 / z + B) + A
    best = -9.0
    for wi in np.linspace(.3, 7, 40):
        for re in (-.2, .05):
            s = complex(re, wi); ds = 1
            try:
                for _ in range(50):
                    h = 1e-6; ds = F(s) / ((F(s + h) - F(s - h)) / (2 * h)); s -= ds
                    if abs(ds) < 1e-11: break
            except (ZeroDivisionError, OverflowError):
                continue
            if abs(ds) < 1e-11 and .2 < s.imag < 9: best = max(best, s.real)
    return best


if __name__ == "__main__":
    print("Change of the limit length with friction and entrance loss, %")
    print("relief flow, fraction of full-lift flow".ljust(42), " 0.1   0.5   1.0")
    for k, (s, leg) in CASES.items():
        out = []
        for qf in (.1, .5, 1.0):
            x0 = np.pi / 2 / np.sqrt(3 + 2 * d / lift(qf)) / equivalent_length(s, leg)
            fn = lambda x: growth(scaled(s, leg, x)[0], qf, .02, .5, scaled(s, leg, x)[1])
            out.append(100 * (brentq(fn, .95 * x0, 1.05 * x0, xtol=1e-6) / x0 - 1))
        print(k.ljust(42), *(f"{v:+.2f}" for v in out))
