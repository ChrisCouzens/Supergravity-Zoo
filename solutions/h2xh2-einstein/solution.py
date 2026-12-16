"""Supersymmetric Einstein solution fibred over H2 x H2 (Gauntlett-Gutowski, beta = 1), F = 0.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

rr_, rho2, th2, ph2 = sp.symbols('r rho theta2 phi2', real=True)
PARAMS = {'ell': rr('0.6', 2)}
COORDS = {t: rr(0, 3), rr_: rr('0.2', 2), th2: rr(0, 6), rho2: rr('0.2', 2), ph2: rr(0, 6)}

def build(p):
    l = p['ell']; chi = 2 * s3 / l
    e0 = [1, 0, 2 / (s3 * chi) * sp.cosh(rr_), 0, -2 / (s3 * chi) * sp.cosh(rho2)]
    g = sp.Matrix(5, 5, lambda i, j: -e0[i] * e0[j]); c = 2 / chi**2
    g[1, 1] += c; g[2, 2] += c * sp.sinh(rr_)**2; g[3, 3] += c; g[4, 4] += c * sp.sinh(rho2)**2
    return [t, rr_, th2, rho2, ph2], g, [0] * 5, l
