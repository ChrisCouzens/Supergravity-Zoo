"""Supersymmetric static charged solution of the gauged theory, with a naked singularity (Gauntlett-Gutowski eq. 3.60).

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'ell': rr('0.6', 2), 'mu': rr('0.2', 2)}
COORDS = {t: rr(0, 3), r: rr('0.3', 3), th: rr('0.2', '2.9'), ph: rr(0, 6), ps: rr(0, 12)}

def build(p):
    l, mu = p['ell'], p['mu']; chi = 2 * s3 / l
    f = 1 / (1 + mu / r**2); W = 1 + chi**2 / 12 * r**2 / f**3
    g = sp.zeros(5); g[0, 0] = -f**2 * W; g[1, 1] = 1 / (f * W)
    h = flat_euler()
    for a in (1, 2, 3):
        for b in (1, 2, 3):
            g[a + 1, b + 1] = h[a, b] / f
    return [t, r, th, ph, ps], g, [s3 / 2 * f, 0, 0, 0, 0], l
