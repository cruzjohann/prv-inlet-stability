"""How the oscillation starts: full pipe against one pipe mode (appendix E).
Both use the same valve, flow and square-root flow law."""
import os, sys
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import d, mu, sg, YMAX, Z_PIPE as Z
from poles_and_routh import q, gc, yb, pb, S
from nonlinear_sweep import amplitude


def estimate(f):
    """Harmonic-balance amplitude for the full pipe, % of maximum lift."""
    eta2 = (3 + 2 * S) * (1 - 1 / f**2) / (1.5 * (1 + S))
    return 100 * np.sqrt(max(eta2, 0)) * yb / YMAX


def one_mode(f, kick, T=3000.0):
    """Nonlinear model with only the quarter-wave pipe mode. Stops when the disc reaches the seat."""
    g = f * gc; G = 2 * Z / g; w2 = (np.pi / 2 / g) ** 2; ms = mu * sg

    def rhs(t, u):
        y, v, eta, pi = u
        return [v, -(y + d) + pb + pi, pi, -G * (ms * max(y, 0) * np.sqrt(max(pb + pi, 0)) - q) - w2 * eta]

    seat = lambda t, u: u[0]
    seat.terminal = True; seat.direction = -1
    s = solve_ivp(rhs, (0, T), [yb + kick * YMAX, 0, 0, 0], method="LSODA",
                  rtol=1e-8, atol=1e-10, events=seat, max_step=0.2)
    if s.t_events[0].size:
        return "hits the seat"
    y = s.y[0][s.t > 0.9 * T]
    return f"{100 * (y.max() - y.min()) / 2 / YMAX:.2f}%"


if __name__ == "__main__":
    print("Full pipe, 0.3% kick: L/L_crit, estimate, simulation")
    for f in (1.002, 1.005, 1.01, 1.02, 1.05):
        print(f"  {f:.3f}  {estimate(f):5.2f}%  {amplitude(f, 0.003, T=6000.0):5.2f}%")
    print("One pipe mode: L/L_crit, result from kicks of 0.2, 1, 2 and 4%")
    for f in (0.97, 0.99, 0.995, 1.002, 1.01, 1.05):
        print(f"  {f:.3f}  " + ", ".join(one_mode(f, k) for k in (0.002, 0.01, 0.02, 0.04)))
