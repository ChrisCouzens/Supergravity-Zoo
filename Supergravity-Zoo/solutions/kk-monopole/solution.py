"""Kaluza-Klein monopole x time: f = 1, omega = 0, Taub-NUT base.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'m': rr('0.2', 3)}
COORDS = {r: rr('0.2', 5), **ANGLES}

def build(p):
    V = 1 + p['m'] / r
    h = sp.zeros(4)
    h[0, 0] = V; h[1, 1] = V * r**2; h[2, 2] = V * r**2 * sp.sin(th)**2
    e = [0, 0, p['m'] * sp.cos(th), 1]          # dpsi + m cos(theta) dphi
    for a in range(4):
        for b in range(4):
            h[a, b] += e[a] * e[b] / V
    return [t, r, th, ph, ps], metric_from(1, (0, 0, 0, 0), h), [0] * 5, None
