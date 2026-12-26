"""How many of seven larger starts still oscillate after 9 s, for lines at 0.60 to 1.02 of the limit."""
from check_rule import *

K = (.1, .2, .35, .5, .65, .8, (YMAX - yb) / YMAX)      # start, fraction of full lift added to the steady lift
FR = (.60, .70, .75, .80, .85, .90, .95, 1.02)
if __name__ == "__main__":
    print("L_eq / L_crit".ljust(42), *(f"{f:.2f}" for f in FR), "   1% start at 0.95 and 1.02, % of full lift")
    for k, (s, leg) in CASES.items():
        x = gc / equivalent_length(s, leg); row = []; small = []
        for f in FR:
            ss, D = scaled(s, leg, x * f); g0 = ss[0][0]; dt = g0 / round(g0 / .006)
            row.append(int(sum(amplitude(simulate(ss, D, k_, 2500., dt)) > 1 for k_ in K)))
            if f in (.95, 1.02): small.append(round(float(amplitude(simulate(ss, D, .01, 2500., dt))), 1))
        print(k.ljust(42), *(f"{n:4d}" for n in row), "  ", small)
