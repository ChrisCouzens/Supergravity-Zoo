# Type IIA checker

`zoo/iia.py` checks the equations of motion of (massive) type IIA supergravity for solutions given as JSON,
in the same format as `iib/` (see `iib/README.md`), with these field keys:

| key | meaning |
|---|---|
| `F0` | Romans mass (a constant expression; parameters allowed) |
| `F2`, `H`, `F4` | field strengths, as forms in the coordinate differentials |
| `frame` | `"einstein"` (default) or `"string"`; a string-frame metric is converted with $g_E=e^{-\phi/2}g_s$ |

Conventions (Einstein frame): $dF_2 = F_0H$, $dF_4 = H\wedge F_2$, and the equations listed at the top of
`zoo/iia.py`. The sign of the $H$-equation source is calibrated by `scripts/calibrate_iia.py` on the
$(0,4)$ black string chain (whose 11d lift passes `scripts/check_m11.py`), the Romans-mass terms on the
D8-brane; the sign of $H\wedge\star F_4$ in the $F_2$ equation is derived from the action, and the sign of
$H\wedge F_4$ in the $F_4$ equation is equivalent to the orientation $\sigma$, which is tried both ways.

    python scripts/check_iia.py iia/examples/*.json iia/controls/*.json
    python scripts/calibrate_iia.py

`examples/`: calibration solutions and D2, D4, D6 branes. `controls/`: negative controls (wrong D8 dilaton
power, D2 harmonic in the wrong dimension, black string chain with a 1% error) that must fail.
