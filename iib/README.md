# Type IIB solutions as JSON, and the equations-of-motion checker

```bash
python scripts/check_iib.py iib/examples/klebanov-tseytlin.json
python scripts/check_iib.py iib/examples/*.json iib/controls/*.json      # what CI runs (about a minute)
python scripts/check_iib.py my-solution.json --nparam 3 --npts 3 --out results/my-check.json
python scripts/check_iib.py my-solution.json --derivatives numeric     # force finite-difference curvature
```

The checker reads a solution written as JSON, then checks every IIB field equation, Bianchi identity and
(when $F_5$ is given in full) self-duality at random points and parameter values, for both orientations. It
prints the worst residual of each equation relative to its largest term, and says which orientations
work. A file can hold one solution, a list of them, or `{"solutions": [...]}`.

## Conventions

Einstein frame, signature $(-,+,\dots,+)$, with the action of Polchinski's textbook (eq. 12.1.26) written in
Einstein frame. In these conventions the equations are:

| | |
|---|---|
| Einstein | $R_{MN}=\tfrac12\partial_M\phi\partial_N\phi+\tfrac12e^{2\phi}F_{1M}F_{1N}+\tfrac1{96}F_{5M\cdots}F_{5N}{}^{\cdots}+\tfrac14e^{-\phi}\big(H_{M\cdots}H_N{}^{\cdots}-\tfrac1{12}g_{MN}H^2\big)+\tfrac14e^{\phi}\big(F_{3M\cdots}F_{3N}{}^{\cdots}-\tfrac1{12}g_{MN}F_3^2\big)$ |
| dilaton | $\Box\phi=e^{2\phi}\lvert F_1\rvert^2-\tfrac12e^{-\phi}\lvert H\rvert^2+\tfrac12e^{\phi}\lvert F_3\rvert^2$ |
| axion | $d(e^{2\phi}\star F_1)=-e^{\phi}H\wedge\star F_3$ |
| $F_3$ | $d(e^{\phi}\star F_3)=F_5\wedge H$ |
| $H$ | $d(e^{-\phi}\star H)=e^{\phi}F_1\wedge\star F_3-F_5\wedge F_3$ |
| Bianchi | $dF_1=0,\quad dH=0,\quad dF_3=-F_1\wedge H,\quad dF_5=H\wedge F_3$ |
| self-duality | $F_5=\star F_5$ |

Here $F_1=dC_0$, $H=dB_2$, $F_3=dC_2-C_0H$ (the gauge-invariant combination: give this one), and
$\lvert F\rvert^2=F_{M_1\dots M_p}F^{M_1\dots M_p}/p!$. The Hodge star is
$(\star F)_{M_1\dots M_q}=\tfrac1{p!}\sqrt{|g|}\,\epsilon_{N_1\dots N_pM_1\dots M_q}F^{N_1\dots N_p}$ with
$\epsilon_{01\cdots9}=\sigma$, the same convention as the 5d checker, so that $F\wedge\star F=\lvert F\rvert^2\mathrm{vol}$.
$\sigma$ is the orientation in the solution's own coordinate order. Both signs are tried. The Chern–Simons
couplings and self-duality make the result depend on it.

With constant $\tau=C_0+ie^{-\phi}$ these equations are invariant under SL(2,ℝ) acting as
$\tau\to(a\tau+b)/(c\tau+d)$ and $(C_2,B_2)\to(aC_2+bB_2,\,cC_2+dB_2)$, with the Einstein-frame metric and
$F_5$ unchanged. Two of the examples are such transforms.

Papers often use other conventions: string frame, $F_5$ normalised differently, $H\to-H$, or
$\epsilon_{01\cdots9}=-1$. Convert before writing the file. If only the Chern–Simons-dependent equations fail,
try flipping the sign of $H$ or of $F_5$.

## Format

```json
{
  "name": "Klebanov-Tseytlin",
  "notes": "free text",
  "coordinates": [{"name": "t", "range": [0, 2]}, ..., {"name": "psi", "range": [0, 12]}],
  "parameters": {"P": [0.5, 1], "a": [20, 40]},
  "definitions": {
    "h": "(a + 81*P**2/2*log(r))/r**4",
    "w2": "(sin(th1)*dth1*dph1 - sin(th2)*dth2*dph2)/2"
  },
  "frame": "einstein",
  "metric": "h**(-1/2)*(-dt**2 + dx1**2 + dx2**2 + dx3**2) + h**(1/2)*(dr**2 + ...)",
  "dilaton": "0",
  "C0": "0",
  "H": "3*P/r*dr*w2",
  "F3": "P*dpsi*w2 + ...",
  "F5_electric": "d(1/h)*dt*dx1*dx2*dx3",
  "orientation": 1,
  "expect": "pass"
}
```

- **coordinates**: exactly ten, in order (the order fixes the orientation). `range` is where random points are
  drawn, inside the chart.
- **parameters**: a range to draw from, or a fixed number.
- **definitions** (optional): evaluated in order. Each may be a function or a differential form and may use
  earlier ones. One-form definitions can also be used in the metric (e.g. `g1**2 + g2**2`).
- **odes** (optional): functions of one coordinate defined by first-order ODE systems; see below.
- **metric**: the line element, with `dX` the differential of coordinate `X`; products such as `dt*dx` are
  symmetrised. Alternatively, a 10×10 list of component strings.
- **derivatives** (optional): how the curvature is computed: `"exact"` (symbolic derivatives), `"numeric"`
  (finite differences, for metrics too large to differentiate symbolically) or `"auto"` (default: numeric
  when the metric has more than 3000 operations). Both give the same verdicts on every example.
- **frame**: `"einstein"` (default) or `"string"`. A string-frame metric is converted with
  $g_E=e^{-\phi/2}g_S$, using the full dilaton (no $g_s$ subtracted).
- **dilaton**: $\phi$ (default 0). Give **C0** (the axion) or **F1** (a one-form), not both.
- **H**, **F3**: three-forms. **F5**: the full five-form, whose self-duality is checked. Or give
  **F5_electric** $f$, and the checker uses $F_5=f+\star f$. Any form left out is zero.
- **orientation** (optional): `1`, `-1` or `"either"`. If set, the check fails unless that orientation works.
- **expect** (optional): `"pass"` (default) or `"fail"` for negative controls.

Forms are written with `dX` for the basis one-forms and `*` for the wedge product, so
`sin(th1)*dth1*dph1` is $\sin\theta_1\,d\theta_1\wedge d\phi_1$. `d(...)` is the exterior derivative, and
`diff(f, X)` a partial derivative. All the SymPy functions are available. Decimal numbers are read as exact
rationals.

## Functions defined by ODEs

Many solutions are known only up to an ODE or an integral. List each system under `odes`, as first-order
equations $f'=\text{rhs}$ in one coordinate, with initial data at a point (which may depend on parameters):

```json
"odes": [{"variable": "tau",
          "equations": {"h": "-4*M**2*l/(K**2*sinh(tau)**2)"},
          "initial": {"at": 1, "values": {"h": "h0"}}}]
```

The unknowns (`h` here) can then be used anywhere, like any other function of that coordinate. A
higher-order ODE is written as a first-order system (the D3 example uses $h'=q$, $q'=-5q/r$), and an integral
$h(\tau)=\int^\tau F$ is the ODE $h'=F$. The right-hand sides may use definitions that do not themselves
depend on the unknowns' derivatives.

The checker solves each system at every point it needs, to the working precision, by Gragg–Bulirsch–Stoer
extrapolation (modified-midpoint steps extrapolated to zero step size, with adaptive order and step), starting
from the nearest point where the solution is already known; nearby finite-difference points then cost one
short step. With exact curvature, derivatives of the unknowns are eliminated through the ODE itself
($h''$ is the derivative of the right-hand side with $h'$ substituted, and so on), so they stay exact. The
integrator reproduces $e^x$, the radial D3 solution and the Klebanov–Strassler warp factor (against
independent quadrature) to all 120 digits.

The solution must be regular on the sampled ranges and the path from the initial point; integration stops
with an error near a singular point.

## Method and what "pass" means

Same as the 5d verifier. At each point, the Ricci tensor and $\Box\phi$ come from exact SymPy derivatives
of the metric and dilaton, or, in numeric mode, from nested 4th-order central differences (steps $10^{-45}$
and $10^{-22}$, in 170-digit arithmetic, so truncation is about $10^{-88}$). Exterior derivatives of forms come from 4th-order central differences, with
step $10^{-30}$ in 120-digit arithmetic. That includes the starred forms, whose components involve the
metric. A solution passes if every component of every equation is below $10^{-30}\times\max(1,\text{largest
term})$. True solutions sit near $10^{-90}$ (exact curvature) or $10^{-86}$ (numeric). The negative controls
fail at $10^{-4}$ to $1$ in both modes.

## Examples and controls

| file | tests |
|---|---|
| `ads5xs5.json`, `ads5xs5-full-F5.json`, `ads5xs5-orientation-flip.json` | $F_5$ in Einstein; self-duality fixing the orientation |
| `d3-multicentre.json` | warped metric, $F_5=(1+\star)\,d(1/h)\wedge dx^{0123}$, no symmetry between centres |
| `d5-multicentre.json`, `ns5-multicentre.json` | string frame, running dilaton, $F_3$ and $H$ |
| `d7-holomorphic.json` | axion and dilaton (holomorphic $\tau$) |
| `ads3xs3xt4.json` | electric and magnetic $F_3$ |
| `klebanov-tseytlin.json` | Chern–Simons terms: $dF_5=H\wedge F_3$ and $F_5\wedge F_3$ in the $H$ equation |
| `klebanov-tseytlin-rotated.json` | $F_5\wedge H$ in the $F_3$ equation (SO(2) rotation of KT) |
| `d5-sl2-transformed.json` | varying axion with both three-forms: the axion equation, $F_1\wedge\star F_3$, $dF_3=-F_1\wedge H$ |
| `d3-radial-ode.json` | $h$ defined by a second-order ODE (as a system), including $h''$ eliminated through it |
| `klebanov-strassler.json` | warp factor defined by its ODE (no closed form), dense metric in the angles, all fluxes and Chern–Simons terms; taken as published (Herzog–Klebanov–Ouyang, hep-th/0108101) and passes with $\sigma=+1$ |

Each control in `controls/` breaks one thing: a flux off by 0.25% or 1%, a non-harmonic $h$, the KT log
coefficient off by 1%, $dC_2$ used in place of $F_3=dC_2-C_0H$, a non-holomorphic $\tau$, the radial D3 ODE
with the wrong power, and the Klebanov–Strassler ODE with its coefficient off by 1%.
