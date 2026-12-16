"""Gutowski-Reall black hole, stored as the a = b case of supersymmetric CCLP.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

_cclp = load_solution('cclp-susy')
PARAMS = {'a': rr('0.05', '0.6'), 'g': rr('0.5', '1.2'), 'q': rr('0.1', 2)}
COORDS = _cclp.COORDS

def build(p):
    a, gg, q = p['a'], p['g'], p['q']
    return _cclp.cclp(a, a, gg, q, q * (1 + 2 * a * gg))
