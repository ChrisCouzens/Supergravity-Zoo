"""Siklos-Kaigorodov waves on AdS5 (gauged theory), Poincaré coordinates.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

yy, zz = sp.symbols('y z', real=True)
PARAMS = {'ell': rr('0.6', 2), 'c': rr('0.2', 2), 'h': rr(-1, 1), 'k': rr(-1, 1), 'm': rr(-1, 1)}
COORDS = {u: rr(0, 3), v: rr(0, 3), x1: rr(-2, 2), yy: rr(-2, 2), zz: rr('0.3', 2)}

def build(p):
    ell = p['ell']
    G = p['c'] * (1 + sp.sin(u) / 2) * zz**4 + p['h'] * sp.cos(u) * (x1**2 - yy**2) + p['k'] * x1 * yy + p['m'] * x1
    c = ell**2 / zz**2
    g = sp.zeros(5)
    g[0, 0] = -c * G; g[0, 1] = g[1, 0] = -c
    g[2, 2] = g[3, 3] = g[4, 4] = c
    return [u, v, x1, yy, zz], g, [0] * 5, ell
