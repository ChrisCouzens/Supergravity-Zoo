"""Shared building blocks for solution files.

Conventions (5d minimal supergravity, see theories.yaml): signature (-,+,+,+,+),
timelike supersymmetric solutions written as  ds^2 = -f^2 (dt+omega)^2 + f^{-1} ds^2(B).
"""
import importlib.util, pathlib
import sympy as sp

R_ = sp.Rational
ROOT = pathlib.Path(__file__).resolve().parent.parent

def rr(lo, hi):
    """Sampler for a random rational in (lo, hi). Used for parameter and coordinate draws."""
    return lambda R: R_(lo) + (R_(hi) - R_(lo)) * R_(R.randint(1, 999), 1000)

# Common coordinate symbols
t, r, th, ph, ps = sp.symbols('t r theta phi psi', real=True)
x1, x2, x3, x4 = sp.symbols('x1 x2 x3 x4', real=True)
u, v, z, rho = sp.symbols('u v z rho', real=True)
xr, yr = sp.symbols('x y', real=True)
s3 = sp.sqrt(3)

ANGLES = {th: rr('0.1', '3.0'), ph: rr(0, 6), ps: rr(0, 12), t: rr(0, 5)}
CART = {x1: rr(-3, 3), x2: rr(-3, 3), x3: rr(-3, 3), x4: rr(-3, 3), t: rr(0, 5)}

def metric_from(f, om_vec, h):
    """-f^2 (dt + omega)^2 + f^{-1} h.  om_vec: the four components of omega on coordinates 1..4
    (coordinate 0 is t); h: 4x4 base metric on coordinates 1..4."""
    e0 = [1] + list(om_vec)
    g = sp.zeros(5)
    for a in range(5):
        for b in range(5):
            g[a, b] = -f**2 * e0[a] * e0[b]
    H = sp.zeros(5); H[1:, 1:] = h
    return g + H / f

def flat_euler():
    """Flat R^4 in Euler coordinates (r, theta, phi, psi): dr^2 + r^2/4 (sigma_1^2+sigma_2^2+sigma_3^2)."""
    h = sp.zeros(4); h[0, 0] = 1
    h[1, 1] = h[2, 2] = h[3, 3] = r**2 / 4; h[2, 3] = h[3, 2] = r**2 / 4 * sp.cos(th)
    return h

def timelike_A(f, om_vec, extra=None):
    """A = (sqrt3/2) f (dt + omega) [+ extra], the gauge field of a timelike solution with G^+ = 0
    (or with G^+ supplied through `extra`)."""
    A = [s3 / 2 * f] + [s3 / 2 * f * o for o in om_vec]
    if extra:
        A = [A[i] + extra[i] for i in range(5)]
    return A

def load_solution(sol_id):
    """Import solutions/<sol_id>/solution.py as a module."""
    path = ROOT / 'solutions' / sol_id / 'solution.py'
    spec = importlib.util.spec_from_file_location(f'zoo_solution_{sol_id.replace("-", "_")}', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
