"""Extremal Reissner-Nordstrom: f^{-1} = 1 + mu/r^2, omega = 0, flat base.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'mu': rr('0.2', 3)}
COORDS = {r: rr('0.2', 5), **ANGLES}

def build(p):
    f = 1 / (1 + p['mu'] / r**2)
    return [t, r, th, ph, ps], metric_from(f, (0, 0, 0, 0), flat_euler()), timelike_A(f, (0, 0, 0, 0)), None
