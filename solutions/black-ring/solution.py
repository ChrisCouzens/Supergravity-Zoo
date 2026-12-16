"""Supersymmetric black ring (Elvang-Emparan-Mateos-Reall) in ring coordinates.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

PARAMS = {'R': rr('0.5', 3), 'q': rr('0.2', 2), 'Q': rr('0.5', 4)}
COORDS = {t: rr(0, 5), yr: rr(-6, '-1.05'), ps: rr(0, 6), xr: rr('-0.95', '0.95'), ph: rr(0, 6)}

def build(p):
    R, q, Q = p['R'], p['q'], p['Q']
    x, y = xr, yr
    finv = 1 + (Q - q**2) / (2 * R**2) * (x - y) - q**2 / (4 * R**2) * (x**2 - y**2)
    f = 1 / finv
    om_phi = -q / (8 * R**2) * (1 - x**2) * (3 * Q - q**2 * (3 + x + y))
    om_psi = R_(3, 2) * q * (1 + y) + q / (8 * R**2) * (1 - y**2) * (3 * Q - q**2 * (3 + x + y))
    X = [t, yr, ps, xr, ph]
    c = R**2 / (x - y)**2
    h = sp.diag(c / (y**2 - 1), c * (y**2 - 1), c / (1 - x**2), c * (1 - x**2))
    om = (0, om_psi, 0, om_phi)
    extra = [0, 0, -s3 / 2 * q / 2 * (1 + y), 0, -s3 / 2 * q / 2 * (1 + x)]
    return X, metric_from(f, om, h), timelike_A(f, om, extra), None
