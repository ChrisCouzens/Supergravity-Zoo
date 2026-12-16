"""Non-singular supersymmetric deformation of AdS5 on the Bergmann base (Gauntlett-Gutowski).

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

rr_ = sp.Symbol('r', positive=True)
PARAMS = {'ell': rr('0.6', 2), 'F1': rr(-1, 1), 'F2': rr(-1, 1)}
COORDS = {t: rr(0, 3), rr_: rr('0.2', 2), th: rr('0.2', '2.9'), ph: rr(0, 6), ps: rr(0, 12)}

def build(p):
    l, F1, F2 = p['ell'], p['F1'], p['F2']; chi = 2 * s3 / l
    a = chi * rr_ / (2 * s3)
    s1 = [0, 0, sp.sin(ps), -sp.cos(ps) * sp.sin(th), 0]
    s2 = [0, 0, sp.cos(ps), sp.sin(ps) * sp.sin(th), 0]
    s3v = [0, 0, 0, sp.cos(th), 1]
    h = sp.zeros(5); h[1, 1] = 1
    for i in range(5):
        for j in range(5):
            h[i, j] += 3 / chi**2 * sp.sinh(a)**2 * (s1[i] * s1[j] + s2[i] * s2[j]) + 3 / chi**2 * sp.sinh(a)**2 * sp.cosh(a)**2 * s3v[i] * s3v[j]
    om = [s3 / chi * sp.sinh(a)**2 * s3v[i] + 3 / chi**2 * sp.tanh(a)**2 * (F1 * s1[i] + F2 * s2[i]) for i in range(5)]
    e0 = [1] + om[1:]
    g = sp.Matrix(5, 5, lambda i, j: -e0[i] * e0[j] + h[i, j])
    A = [3 * s3 / (2 * chi**2) * sp.tanh(a)**2 * (F1 * s1[i] + F2 * s2[i]) for i in range(5)]
    return [t, rr_, th, ph, ps], g, A, l
