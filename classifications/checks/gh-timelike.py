"""Ungauged timelike class, Gibbons-Hawking base: the general construction from four harmonic
functions H, K, L, M on R^3, checked with one-centre functions whose eight constants are all random.

    f^{-1} = K^2/H + L,   omega = omega_5 (dpsi + chi) + omega_hat,
    omega_5 = K^3/H^2 + (3/2) K L / H + M,
    curl chi = grad H,   curl omega_hat = H grad M - M grad H + (3/2)(K grad L - L grad K),
    A = (sqrt3/2) [ f (dt + omega) - (K/H)(dpsi + chi) - xi ],   curl xi = -grad K.
"""
from zoo.helpers import *

PARAMS = {k: rr('0.2', 3) for k in ('h1', 'k0', 'k1', 'l0', 'l1', 'm0', 'm1')}
PARAMS['h0'] = rr('0.5', 2)
COORDS = {t: rr(0, 5), r: rr('0.3', 4), th: rr('0.2', '2.9'), ph: rr(0, 6), ps: rr(0, 12)}

def build(p):
    H = p['h0'] + p['h1'] / r; K = p['k0'] + p['k1'] / r
    L = p['l0'] + p['l1'] / r; M = p['m0'] + p['m1'] / r
    f = 1 / (K**2 / H + L)
    w5 = K**3 / H**2 + R_(3, 2) * K * L / H + M
    c = p['h0'] * p['m1'] - p['h1'] * p['m0'] + R_(3, 2) * (p['k0'] * p['l1'] - p['k1'] * p['l0'])
    e5 = [0, 0, 0, p['h1'] * sp.cos(th), 1]               # dpsi + chi, chi = h1 cos(theta) dphi
    om = [w5 * e5[i] for i in range(5)]
    om[3] += c * sp.cos(th)                               # omega_hat = c cos(theta) dphi
    h = sp.zeros(5)
    for a in range(5):
        for b in range(5):
            h[a, b] = e5[a] * e5[b] / H
    h[1, 1] += H; h[2, 2] += H * r**2; h[3, 3] += H * r**2 * sp.sin(th)**2
    e0 = [1] + om[1:]
    g = sp.zeros(5)
    for a in range(5):
        for b in range(5):
            g[a, b] = -f**2 * e0[a] * e0[b] + h[a, b] / f
    B = [K / H * e5[i] for i in range(5)]; B[3] += -p['k1'] * sp.cos(th)   # xi = -k1 cos(theta) dphi
    A = [s3 / 2 * (f * e0[i] - B[i]) for i in range(5)]
    return [t, r, th, ph, ps], g, A, None
