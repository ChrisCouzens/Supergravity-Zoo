"""Minkowski space: f = 1, omega = 0, flat base.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {}
COORDS = {r: rr('0.2', 5), **ANGLES}

def build(p):
    return [t, r, th, ph, ps], metric_from(1, (0, 0, 0, 0), flat_euler()), [0] * 5, None
