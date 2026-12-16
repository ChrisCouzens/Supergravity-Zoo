"""Gauged null class, checked on the Siklos-Kaigorodov waves on AdS5 (Poincaré coordinates):

    ds^2 = (l^2/z^2) (-2 du dv - G du^2 + dx^2 + dy^2 + dz^2),
    G = c(u) z^4 + h(u)(x^2 - y^2) + k(u) x y + m(u) x,   A = 0.

build() gives the solution (field equations; 2 of 8 supercharges, as for generic null solutions).
extra() checks that it has the Gauntlett-Gutowski null form with
H = z^2/l^2, S = l^3/z^3, x^1 = l^3/(2 z^2), a = 0, F = G, and chi = -2 sqrt3/l:
grad_1 S = -(sqrt3/2) chi H S, the second-order equation for S, and F_23 = 0 as required by A = 0.
"""
from zoo.helpers import *

yy, zz = sp.symbols('y z', real=True)
PARAMS = {'ell': rr('0.6', 2), 'c': rr('0.2', 2), 'h': rr(-1, 1), 'k': rr(-1, 1), 'm': rr(-1, 1)}
COORDS = {u: rr(0, 3), v: rr(0, 3), x1: rr(-2, 2), yy: rr(-2, 2), zz: rr('0.3', 2)}
SUPERCHARGES = 2

def build(p):
    ell = p['ell']
    G = p['c'] * (1 + sp.sin(u) / 2) * zz**4 + p['h'] * sp.cos(u) * (x1**2 - yy**2) + p['k'] * x1 * yy + p['m'] * x1
    c = ell**2 / zz**2
    g = sp.zeros(5)
    g[0, 0] = -c * G; g[0, 1] = g[1, 0] = -c
    g[2, 2] = g[3, 3] = g[4, 4] = c
    return [u, v, x1, yy, zz], g, [0] * 5, ell

def extra(Rn):
    ell = PARAMS['ell'](Rn); chi = -2 * s3 / ell
    w = sp.Symbol('w', positive=True)                    # w = x^1 of Gauntlett-Gutowski
    z_of_w = sp.sqrt(ell**3 / (2 * w))
    H = z_of_w**2 / ell**2; S = ell**3 / z_of_w**3
    res = [sp.simplify(sp.diff(S, w) + s3 / 2 * chi * H * S),                     # (4.15)
           sp.simplify(S * sp.diff(S, w, 2) - sp.diff(S, w)**2 / 3),              # (4.19), S = S(x^1)
           sp.simplify(chi / 2 - s3 / 2 * sp.diff(H, w) / H**2),                  # F_23 = 0
           sp.simplify(H**2 * sp.diff(z_of_w, w)**-2 - ell**2 / z_of_w**2 * 1)]   # H^2 dx1^2 = (l^2/z^2) dz^2
    return max(abs(sp.N(r.subs(w, sp.Rational(7, 5)), 50)) for r in res)
