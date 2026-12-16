"""Supersymmetric magnetic black string in AdS5 with H2 cross-sections (gauged theory), in closed form.
Gauntlett-Gutowski's null-class string has a profile P with P P'' - P'^2/3 - k = 0; with P = y^{3/2}
this becomes y'' = 2k/(3y^2), with first integral y'^2 = c^2 - 4k/(3y). Using y as the radial
coordinate (k = -1) makes the metric explicit.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

yv = sp.Symbol('y', positive=True)
PARAMS = {'ell': rr('0.6', 2), 'c': rr('0.3', 2)}
COORDS = {u: rr(0, 3), v: rr(0, 3), yv: rr('0.2', 4), th: rr('0.2', 2), ph: rr(0, 6)}

def build(p):
    l, c = p['ell'], p['c']
    chi = 2 * s3 / l
    yp = sp.sqrt(c**2 + R_(4, 3) / yv)
    g = sp.zeros(5)
    g[0, 1] = g[1, 0] = chi * yv / (s3 * yp)
    g[2, 2] = 3 / chi**2 / yv**2
    w = 3 / chi**2 * (c**2 * yv + R_(4, 3))
    g[3, 3] = w; g[4, 4] = w * sp.sinh(th)**2
    return [u, v, yv, th, ph], g, [0, 0, 0, 0, sp.cosh(th) / chi], l
