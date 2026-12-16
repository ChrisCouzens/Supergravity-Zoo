"""Supersymmetric Chong-Cvetic-Lu-Pope black hole (hep-th/0506029).

Written in CCLP's conventions (signature -++++) and converted with g -> -g, A -> A/2.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

def cclp(a, b, gg, q, m):
    Dth = 1 - a**2 * gg**2 * sp.cos(th)**2 - b**2 * gg**2 * sp.sin(th)**2
    rho2 = r**2 + a**2 * sp.cos(th)**2 + b**2 * sp.sin(th)**2
    Xa, Xb = 1 - a**2 * gg**2, 1 - b**2 * gg**2
    Dr = ((r**2 + a**2) * (r**2 + b**2) * (1 + gg**2 * r**2) + q**2 + 2 * a * b * q) / r**2 - 2 * m
    fF = 2 * m * rho2 - q**2 + 2 * a * b * q * gg**2 * rho2
    nu = [0, 0, 0, b * sp.sin(th)**2, a * sp.cos(th)**2]
    om = [0, 0, 0, a * sp.sin(th)**2 / Xa, b * sp.cos(th)**2 / Xb]
    dt = [1, 0, 0, 0, 0]
    g = sp.zeros(5)
    def sym(w1, w2, c):
        for i in range(5):
            for k in range(5):
                g[i, k] += c * (w1[i] * w2[k] + w2[i] * w1[k]) / 2
    w = [Dth * ((1 + gg**2 * r**2) * rho2 * dt[i] + 2 * q * nu[i]) / (Xa * Xb * rho2) for i in range(5)]
    sym(w, dt, -1)
    sym(nu, om, 2 * q / rho2)
    dmo = [Dth * dt[i] / (Xa * Xb) - om[i] for i in range(5)]
    sym(dmo, dmo, fF / rho2**2)
    g[1, 1] += rho2 / Dr; g[2, 2] += rho2 / Dth
    g[3, 3] += (r**2 + a**2) / Xa * sp.sin(th)**2
    g[4, 4] += (r**2 + b**2) / Xb * sp.cos(th)**2
    A = [s3 * q / rho2 * (Dth * dt[i] / (Xa * Xb) - om[i]) for i in range(5)]
    return [t, r, th, ph, ps], -g, [ai / 2 for ai in A], 1 / gg

PARAMS = {'a': rr('0.05', '0.6'), 'b': rr('0.05', '0.6'), 'g': rr('0.5', '1.2'), 'q': rr('0.1', 2)}
COORDS = {t: rr(0, 5), r: rr('0.5', 4), th: rr('0.1', '1.45'), ph: rr(0, 6), ps: rr(0, 6)}

def build(p):
    a, b, gg, q = p['a'], p['b'], p['g'], p['q']
    return cclp(a, b, gg, q, q * (1 + a * gg + b * gg))   # supersymmetry: m = q(1 + ag + bg)
