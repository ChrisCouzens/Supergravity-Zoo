"""AdS2 x S3: f^{-1} = mu/r^2, omega = 0.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'mu': rr('0.2', 3)}
COORDS = {r: rr('0.2', 5), **ANGLES}

def build(p):
    f = r**2 / p['mu']
    return [t, r, th, ph, ps], metric_from(f, (0, 0, 0, 0), flat_euler()), timelike_A(f, (0, 0, 0, 0)), None
