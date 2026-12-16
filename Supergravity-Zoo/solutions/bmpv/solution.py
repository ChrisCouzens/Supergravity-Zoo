"""BMPV black hole: f^{-1} = 1 + mu/r^2, omega = j/(2r^2) sigma_3, flat base, G^+ = 0.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

def bmpv_like(finv, j):
    f = 1 / finv
    om = (0, 0, j * sp.cos(th) / (2 * r**2), j / (2 * r**2))   # omega = j/(2 r^2) sigma_3
    return [t, r, th, ph, ps], metric_from(f, om, flat_euler()), timelike_A(f, om), None

PARAMS = {'mu': rr('0.2', 3), 'j': rr(-2, 2)}
COORDS = {r: rr('0.2', 5), **ANGLES}

def build(p):
    return bmpv_like(1 + p['mu'] / r**2, p['j'])
