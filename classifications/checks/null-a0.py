"""Ungauged null class with a = 0 and u-independent H: checked with a two-centre H and a
u-dependent harmonic F, in cylindrical coordinates (rho, z, phi) on R^3.

    ds^2 = -H^{-1} (F du^2 + 2 du dv) + H^2 dx.dx,   F = -(sqrt3/2) *_3 dH,
    nabla^2 H = 0,   nabla^2 F = 0.
"""
from zoo.helpers import *

Z = sp.Symbol('Z', real=True)
PARAMS = {'P1': rr('0.2', 2), 'P2': rr('0.2', 2), 'z1': rr(-1, 0), 'z2': rr('0.2', 1),
          'q0': rr(-1, 1), 'q1': rr('0.2', 2), 'z3': rr('1.5', 3), 'c': rr(-2, 2)}
COORDS = {u: rr(0, 3), v: rr(0, 3), rho: rr('0.2', 2), Z: rr(-1, 1), ph: rr(0, 6)}

def build(p):
    d = lambda zi: sp.sqrt(rho**2 + (Z - zi)**2)
    H = 1 + p['P1'] / d(p['z1']) + p['P2'] / d(p['z2'])
    Fc = p['q0'] + p['q1'] / d(p['z3']) + p['c'] * sp.sin(u) * (rho**2 - 2 * Z**2)
    g = sp.zeros(5)
    g[0, 0] = -Fc / H; g[0, 1] = g[1, 0] = -1 / H
    g[2, 2] = g[3, 3] = H**2; g[4, 4] = H**2 * rho**2
    A = [0, 0, 0, 0, s3 / 2 * (p['P1'] * (Z - p['z1']) / d(p['z1']) + p['P2'] * (Z - p['z2']) / d(p['z2']))]
    return [u, v, rho, Z, ph], g, A, None
