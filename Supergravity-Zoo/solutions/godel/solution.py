"""Goedel universe: f = 1, omega = gamma (x1 dx2 - x2 dx1 - x3 dx4 + x4 dx3), d omega anti-self-dual.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'gamma': rr(-2, 2)}
COORDS = CART

def build(p):
    G = p['gamma']
    om = (0, -G * x2, G * x1, G * x4, -G * x3)
    return [t, x1, x2, x3, x4], metric_from(1, om[1:], sp.eye(4)), timelike_A(1, om[1:]), None
