"""Near-horizon geometry with a homogeneous SL(2,R) horizon (Gutowski-Reall), gauged theory.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

rr_, xx, yy, zz = sp.symbols('r x y z', real=True)
PARAMS = {'ell': rr('0.6', 2), 'd': rr('0.05', '0.95')}     # Delta = d sqrt3 / l, 0 <= Delta < sqrt3/l
COORDS = {u: rr(0, 3), rr_: rr('0.2', 2), xx: rr('0.3', 2), yy: rr(-2, 2), zz: rr(0, 3)}

def build(p):
    l = p['ell']; D = p['d'] * s3 / l; k = 3 / l**2 - D**2
    e3 = [0, 0, 0, D / k / xx, 1]
    g = sp.zeros(5)
    g[0, 0] = -rr_**2 * D**2; g[0, 1] = g[1, 0] = 1
    for i in range(5):
        g[0, i] += -3 * rr_ / l * e3[i]; g[i, 0] += -3 * rr_ / l * e3[i]
        for j in range(5):
            g[i, j] += e3[i] * e3[j]
    g[2, 2] += 1 / (k * xx**2); g[3, 3] += 1 / (k * xx**2)
    A = [s3 / 2 * D * rr_, 0, 0, -s3 / (2 * l * k) / xx, 0]
    return [u, rr_, xx, yy, zz], g, A, l
