# Relief valve inlet line stability

Supporting material for two LinkedIn articles by Johann Cruz:

- [Beyond the 3% Rule (Part 2): Where the Quarter-Wave Equation Comes From](https://www.linkedin.com/pulse/beyond-3-rule-part-2-where-quarter-wave-equation-comes-johann-cruz-telfc/)
- Beyond the 3% Rule (Part 3): Inlet Lines With Reducers and Side Legs

> For discussion and learning. Not a design method. The results come from simplified
> models and a small number of published tests.

## Part 2: straight inlet line

| File | What it holds |
| --- | --- |
| `appendices.pdf` | Appendices A to G: model and linearisation, poles and pole map, Routh table, Hopf bifurcation and phase portraits, nonlinear results, full pipe and further crossings, L_crit from vendor data |
| `figures/` | All figures used in the article and the appendices |
| `code/model.py` | Dimensionless valve, pipe and vessel model (2J3 valve, water) |
| `code/poles_and_routh.py` | Poles, Routh table first column and the QWM check at 0.8, 1.0 and 1.2 x L_crit |
| `code/nonlinear_sweep.py` | Bifurcation sweep with the nonlinear model (article Figure 2) |
| `code/one_mode_check.py` | How the oscillation starts: full pipe against one pipe mode |

## Part 3: reducers and closed side legs

| File | What it holds |
| --- | --- |
| `part3/Inlet_Reducers_and_Side_Legs_Cruz.pdf` | Derivation of the equivalent length, equations for two pipe sizes and a closed leg, checks, comparison with published work, limits |
| `part3/figures/` | The two figures used in the article |
| `part3/code/inlet_network.py` | Pipe frequencies, equivalent length, poles and runs with time for any layout |
| `part3/code/check_rule.py` | The rule on named and random layouts, and the hand rule for small changes |
| `part3/code/larger_starts.py` | Runs with a larger disc movement at the start |
| `part3/code/friction_check.py` | Effect of pipe friction and an entrance loss on the limit |
| `part3/code/results.txt` | Output of the three scripts |

Interactive version: [Relief valve inlet layout demo](https://cruzjohann.github.io/engcalc/inlet-layout/)

## Main results

**Part 2.** For a straight inlet line in liquid service from a large vessel, with no disc damping, the
steady opening of the valve loses stability when the line is longer than

L_crit = a / (4 f_v) x 1 / sqrt(3 + 2S),   with S = x_p / x and x_p = p_set A_s / k

(a: speed of sound in the line, f_v: valve natural frequency, x_p: spring precompression,
x: lift at the relief flow). The derivation and its limits are in `appendices.pdf`.

**Part 3.** For a line with reducers or closed side legs, L_crit is compared with the equivalent length

L_eq = a / (4 f_1)

where f_1 is the lowest natural frequency of the piping with the valve end closed.

## Running the code

Python 3 with numpy and scipy. numba is optional. With it the sweep takes a few seconds,
without it more than half an hour:

```
cd code
python poles_and_routh.py
python nonlinear_sweep.py
python one_mode_check.py
cd ../part3/code
python check_rule.py
python larger_starts.py
python friction_check.py
```

## References

- Burhani, G., Hős, C. (2023). Technische Mechanik, 43(1), 138–150. doi:10.24352/UB.OVGU-2023-051
- Chaudhry, M.H. (2014). Applied Hydraulic Transients, 3rd ed. Springer.
- Hős, C.J., Champneys, A.R., Paul, K., McNeely, M. (2016). Dynamic behaviour of direct spring loaded pressure relief valves: III. Valves in liquid service. Journal of Loss Prevention in the Process Industries.
- Hős, C.J., Champneys, A.R., Paul, K., McNeely, M. (2017). Dynamic behaviour of direct spring loaded pressure relief valves connected to inlet piping: IV. Review and recommendations. Journal of Loss Prevention in the Process Industries. doi:10.1016/j.jlp.2017.04.005
- Smith, D., Desai, A. (2025). Process Safety Progress, 44(4), 722–729. doi:10.1002/prs.70012
- Melhem, G.A. (2024). Analysis of PRV Stability in Relief Systems, Part II: Screening. ioMosaic Corporation, Revision 2.
- Strogatz, S.H. (2015). Nonlinear Dynamics and Chaos, 2nd ed. Westview Press.
- Tang, H., Erdodi, I., Champneys, A.R., Hős, C.J. (2026). Enhanced stability of pressure relief valves: mechanistic design and analysis. arXiv:2603.19015
