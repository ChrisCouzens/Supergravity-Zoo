"""Gauged timelike class: with the Bergmann space (Kähler-Einstein, R = -24/L^2) as base,
f = -2 chi^2 / R = 1 fixes L = 2 sqrt3 / chi; G^+ = 0, and F = 0 requires d omega = (chi/sqrt3) X.
The result must be AdS5 with radius ell = 2 sqrt3 / chi. Checks f = -2chi^2/R, the AdS radius and
the Kähler-form term in F together.
"""
from zoo.helpers import *

PARAMS = {'chi': rr('0.4', 2)}
COORDS = {t: rr(0, 5), r: rr('0.1', '1.5'), th: rr('0.2', '2.9'), ph: rr(0, 6), ps: rr(0, 12)}

def build(p):
    chi = p['chi']; ell = 2 * s3 / chi; L = ell
    sh, ch = sp.sinh(r), sp.cosh(r)
    w = (chi / s3) * (L**2 / 4) * sh**2               # omega = w sigma_3
    e0 = [1, 0, 0, w * sp.cos(th), w]
    hb = sp.zeros(5); hb[1, 1] = L**2
    hb[2, 2] = L**2 * sh**2 / 4
    hb[3, 3] = L**2 * (sh**2 / 4 * sp.sin(th)**2 + sh**2 * ch**2 / 4 * sp.cos(th)**2)
    hb[4, 4] = L**2 * sh**2 * ch**2 / 4; hb[3, 4] = hb[4, 3] = L**2 * sh**2 * ch**2 / 4 * sp.cos(th)
    g = sp.zeros(5)
    for a in range(5):
        for b in range(5):
            g[a, b] = -e0[a] * e0[b] + hb[a, b]
    return [t, r, th, ph, ps], g, [0] * 5, ell
