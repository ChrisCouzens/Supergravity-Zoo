"""Calibration of the 11d Killing spinor counter (zoo/killing11.py). Exits non-zero if any case fails.

Fixes the conventions: with D_M = nabla_M + 1/288 (Gamma_M^{NPQR} - 8 delta Gamma^{PQR}) G_NPQR and the
gamma-matrix sign REP equal to the orientation sigma of the solution, the maximally supersymmetric
backgrounds have flat supercovariant connections, the branes keep 16, a non-solution keeps none, and
solutions with G^G != 0 are supersymmetric only for REP = sigma.
"""
import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from zoo.killing11 import count_json
ROOT = pathlib.Path(__file__).resolve().parent.parent
cases = [('m11/ads/ads4xs7.json', 1, 32), ('m11/ads/ads7xs4.json', 1, 32), ('m11/examples/m2-brane.json', 1, 16),
         ('m11/examples/m5-brane.json', 1, 16), ('m11/controls/ads4xs7-wrong-radius.json', 1, 0),
         ('m11/ads/u4-squashed-80.json', 1, 16), ('m11/ads/u4-squashed-80.json', -1, 0),
         ('m11/ads/ads2-q111-mesonic.json', -1, 4), ('m11/ads/ads2-q111-mesonic.json', 1, 0)]
bad = 0
for f, sg, want in cases:
    k, _ = count_json(ROOT / f, sg)
    ok = k == want; bad += not ok
    print(f"{f:<42} REP={sg:+d}  kernel {k:>2}  expected {want:>2}  {'ok' if ok else 'FAIL'}", flush=True)
sys.exit(1 if bad else 0)
