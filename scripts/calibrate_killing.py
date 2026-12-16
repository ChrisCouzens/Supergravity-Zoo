"""Reproduce how the coefficients of the supercovariant connection in zoo/killing.py were fixed.

Scans candidate coefficients and reports which choices make the known maximally supersymmetric
solutions flat (all 8 supercharges), and which give the Gutowski-Reall black hole exactly 2:

  1. AdS2 x S3 flat              -> ALPHA = +-i/(4 sqrt3) with BETA = -4 ALPHA
  2. NH-BMPV and Goedel flat     -> REP = -sigma (sigma = orientation sign of the solution)
  3. AdS5 flat                   -> KAPPA = +-1/2
  4. Gutowski-Reall: 2 charges   -> LAMBDA = -2 sqrt3 i KAPPA

Run:  python scripts/calibrate_killing.py      (a few minutes)
"""
import itertools, random
import mpmath as mp
import sympy as sp
from common import ROOT  # noqa: F401  (sets up the import path)
from zoo.helpers import load_solution
from zoo import killing as K

I = mp.mpc(0, 1); S3 = mp.sqrt(3)

def count(sid, conv, rep, deriv):
    m = load_solution(sid); R = random.Random(3)
    p = {k: g(R) for k, g in m.PARAMS.items()}
    X, g, A, ell = m.build(p)
    pt = [mp.mpmathify(sp.N(m.COORDS[x](R), 110)) for x in X]
    return 2 * K.Spinors(X, g, A, ell, conv, rep).count(pt, deriv)[0]

def main():
    print('1. AdS2 x S3 (expect 8):')
    for a, rep in itertools.product([1, -1, I, -I], [1, -1]):
        conv = {'ALPHA': a / (4 * S3), 'BETA': -a / S3, 'KAPPA': 0, 'LAMBDA': 0}
        print(f'   ALPHA*4sqrt3 = {a}, REP = {rep}: {count("ads2xs3", conv, rep, False)}')
    base = {'ALPHA': I / (4 * S3), 'BETA': -I / S3, 'KAPPA': 0, 'LAMBDA': 0}
    print('2. NH-BMPV (sigma = -1) and Goedel (sigma = +1), ALPHA = i/(4 sqrt3) (expect 8):')
    for sid in ('nh-bmpv', 'godel'):
        for rep in (1, -1):
            print(f'   {sid}, REP = {rep}: {count(sid, base, rep, False)}')
    print('3. AdS5 (expect 8):')
    for kap in (mp.mpf(1) / 2, -mp.mpf(1) / 2, I / 2, -I / 2):
        print(f'   KAPPA = {kap}: {count("ads5", dict(base, KAPPA=kap), -1, False)}')
    print('4. Gutowski-Reall (sigma = +1, REP = -1), KAPPA = 1/2 (expect 2):')
    for lam in (I * S3, -I * S3, I * S3 / 2, -I * S3 / 2, 2 * I * S3, -2 * I * S3):
        print(f'   LAMBDA/i = {mp.nstr(lam / I, 4)}: {count("gutowski-reall", dict(base, KAPPA=mp.mpf(1) / 2, LAMBDA=lam), -1, True)}')

if __name__ == '__main__':
    main()
