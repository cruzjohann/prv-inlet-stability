"""Checks of the equivalent-length rule: named layouts, both sides of the limit, random layouts,
and the hand rule for small changes. 2 in and 3 in pipe, Schedule 40, with the 2J3 valve."""
from inlet_network import *

r = (77.9 / 52.5) ** 2                          # area ratio 3 in / 2 in
CASES = {"straight 2 in": ([(gc, 1.)], None),
         "3 in then 2 in, equal halves": ([(gc / 2, r), (gc / 2, 1.)], None),
         "2 in then 3 in, equal halves": ([(gc / 2, 1.), (gc / 2, r)], None),
         "2 in with 2 in leg at mid-line, leg 0.5 L": ([(gc / 2, 1.), (gc / 2, 1.)], (0, 0.5 * gc, 1.))}


def scaled(s, leg, x):
    return [(g * x, a) for g, a in s], None if leg is None else (leg[0], leg[1] * x, leg[2])


if __name__ == "__main__":
    print("Each layout scaled to its own limit: total length / L_crit at the limit,")
    print("then growth rate and end amplitude (% of full lift, 1% start) at 0.97 and 1.03 of the limit")
    for k, (s, leg) in CASES.items():
        x = gc / equivalent_length(s, leg); out = []
        for f in (0.97, 1.03):
            ss, D = scaled(s, leg, x * f); g0 = min(g for g, _ in ss); dt = g0 / max(1, round(g0 / 0.004))
            out.append((round(float(poles(ss, D)[0].real), 4), round(float(amplitude(simulate(ss, D, 0.01, 2000., dt))), 2)))
        print(f"  {k:42s} {x:.3f}  {out}")

    rng = np.random.default_rng(1); bad = near = 0; N = 200
    for _ in range(N):
        n = int(rng.integers(1, 4)); s = [(rng.uniform(.1, 1.2) * gc, rng.uniform(.3, 3)) for _ in range(n)]; s[-1] = (s[-1][0], 1.)
        leg = (int(rng.integers(0, n - 1)), rng.uniform(.05, 1.2) * gc, rng.uniform(.3, 1.5)) if n > 1 and rng.random() < .6 else None
        low = pipe_modes(s, leg)[0] / ONSET
        if abs(low - 1) < .02:
            near += 1; continue
        pl = poles(s, leg, rng=(0.3, 9.0)); top = pl[0].real if pl else -1.0
        bad += (top > 1e-6) != (low < 1)
    print(f"Random layouts: {N}, within 2% of the limit and left out: {near}, disagreements in the rest: {bad}")

    print("Hand rule for small changes, L_eq / L (exact, hand rule)")
    def hand(secs=(), leg=None):
        dl = 0.0
        for z0, z1, A in secs:
            F = lambda z: z / 2 + np.sin(np.pi * z) / (2 * np.pi)
            C = F(z1) - F(z0); dl += (1 / A - 1) * C + (A - 1) * ((z1 - z0) - C)
        return 1 + dl + (leg[0] * np.sin(np.pi * leg[1] / 2) ** 2 if leg else 0)
    r15 = (40.9 / 52.5) ** 2; e = lambda s, leg=None: equivalent_length([(g * gc, a) for g, a in s], leg and (0, leg * gc, 1.)) / gc
    for q in (0.1, 0.2):
        print(f"  1.5 in nozzle, first {q:.0%}: {e([(q, r15), (1 - q, 1.)]):.3f} {hand([(0, q, r15)]):.3f}")
    print(f"  3 in piece, last 10%: {e([(0.9, 1.), (0.1, r)]):.3f} {hand([(0.9, 1, r)]):.3f}")
    for q in (0.125, 0.375, 0.625):
        print(f"  leg {q} L at mid-line: {e([(0.5, 1.), (0.5, 1.)], q):.3f} {hand((), (q, 0.5)):.3f}")
