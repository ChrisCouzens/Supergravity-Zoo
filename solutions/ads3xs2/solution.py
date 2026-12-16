"""AdS3 x S2: near-horizon limit of the string, H = P/rho.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

def string_like(H, P):
    X = [t, z, rho, th, ph]
    g = sp.diag(1 / H, -1 / H, -H**2, -H**2 * rho**2, -H**2 * rho**2 * sp.sin(th)**2)
    A = [0, 0, 0, 0, s3 / 2 * P * sp.cos(th)]
    return X, g, A, None

COORDS = {th: rr('0.1', '3.0'), ph: rr(0, 6), t: rr(0, 5), z: rr(0, 5), rho: rr('0.2', 5)}

PARAMS = {'P': rr('0.2', 3)}

def build(p):
    return string_like(p['P'] / rho, p['P'])
