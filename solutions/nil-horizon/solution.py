"""Near-horizon geometry with a homogeneous Nil horizon (Gutowski-Reall), gauged theory.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

rr_, xx, yy, zz = sp.symbols('r x y z', real=True)
PARAMS = {'ell': rr('0.6', 2)}
COORDS = {u: rr(0, 3), rr_: rr('0.2', 2), xx: rr(-2, 2), yy: rr(-2, 2), zz: rr(0, 3)}

def build(p):
    l = p['ell']
    e3 = [0, 0, s3 / (2 * l) * yy, -s3 / (2 * l) * xx, 1]     # dz + (sqrt3/2l)(y dx - x dy)
    g = sp.zeros(5)
    g[0, 0] = -3 * rr_**2 / l**2; g[0, 1] = g[1, 0] = 1
    for i in range(5):
        g[0, i] += -3 * rr_ / l * e3[i]; g[i, 0] += -3 * rr_ / l * e3[i]
        for j in range(5):
            g[i, j] += e3[i] * e3[j]
    g[2, 2] += 1; g[3, 3] += 1
    A = [R_(3, 2) / l * rr_, 0, -s3 / (4 * l) * yy, s3 / (4 * l) * xx, 0]
    return [u, rr_, xx, yy, zz], g, A, l
