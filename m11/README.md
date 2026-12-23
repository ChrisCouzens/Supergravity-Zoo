# Eleven-dimensional solutions as JSON, and the equations-of-motion checker

```bash
python scripts/check_m11.py m11/examples/*.json m11/controls/*.json m11/ads/*.json   # what CI runs
```

Same format and method as the type IIB checker (`iib/README.md`, `zoo/iib.py`), with eleven coordinates and
one field, the four-form `G` (no dilaton, no frame). Alternatively give `G_dual`, the 7-form $\star_{11}G$ (as many uplift formulas do); the checker then uses $G=-\star W$, since $\star\star=-1$ on 7-forms in eleven Lorentzian dimensions. `zoo/m11.py` reuses the IIB geometry, finite-difference
and ODE code with N = 11.

## Conventions (theories.yaml, 11d; Gauntlett–Pakis)

| | |
|---|---|
| Einstein | $R_{MN}=\tfrac1{12}\big(G_{MPQR}G_N{}^{PQR}-\tfrac1{12}g_{MN}G^2\big)$ |
| Maxwell | $d\star G+\tfrac12G\wedge G=0$ |
| Bianchi | $dG=0$ |

Hodge star as for IIB, with $\epsilon_{0\cdots10}=\sigma$ in the solution's coordinate order; both signs are tried.

## Calibration (m11/examples, m11/controls)

AdS$_4\times S^7$, AdS$_7\times S^4$, the M2- and M5-branes pass. They have $G\wedge G=0$, so they do not see
the Chern–Simons sign; the M2-brane with constant transverse flux $k(dy^{1234}\pm dy^{5678})$ and
$H=1+q/r^6-k^2r^2/16$ does. The self-dual choice passes only with $\sigma=+1$ and the anti-self-dual one only
with $\sigma=-1$ (each fails the Maxwell equation by order one with the other sign). Controls (flux 1% off,
wrong warp power, wrong sphere radius) fail at $10^{-2}$ to $1$; passes are at $10^{-86}$ or below.

## AdS catalogue (m11/ads)

One file per solution listed under `solutions:` in `ads/m-theory.yaml`.
