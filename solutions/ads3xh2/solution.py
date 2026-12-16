"""AdS3 x H2 with magnetic flux on H2 (gauged theory): near-horizon geometry of the magnetic black strings.

build(p) returns (coordinates, metric, gauge potential, AdS radius or None)
in the conventions of theories.yaml. PARAMS and COORDS give the ranges sampled by the verifier."""
from zoo.helpers import *

yy, zz = sp.symbols('y z', real=True)
PARAMS = {'ell': rr('0.6', 2)}
COORDS = {t: rr(0, 3), yy: rr(-2, 2), zz: rr('0.3', 2), th: rr('0.2', 2), ph: rr(0, 6)}

def build(p):
    ell = p['ell']
    L1s, L2s = 4 * ell**2 / 9, ell**2 / 3                  # AdS3 radius 2l/3, H2 radius l/sqrt3
    g = sp.diag(-L1s / zz**2, L1s / zz**2, L1s / zz**2, L2s, L2s * sp.sinh(th)**2)
    return [t, yy, zz, th, ph], g, [0, 0, 0, 0, s3 / 6 * ell * sp.cosh(th)], ell
