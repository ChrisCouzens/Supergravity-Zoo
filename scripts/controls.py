"""Negative controls: deliberately broken solutions that the checker must reject.
Exits non-zero if any broken solution passes, which would mean the checker has lost sensitivity."""
import types
import sympy as sp
from common import ROOT
from zoo.helpers import load_solution, xr
from zoo.check import run_solution

def load_check(cid):
    import importlib.util
    path = ROOT / 'classifications' / 'checks' / (cid + '.py')
    spec = importlib.util.spec_from_file_location('zoo_check_' + cid.replace('-', '_'), path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

def broken(sol_id, modify, loader=load_solution):
    base = loader(sol_id)
    m = types.SimpleNamespace(PARAMS=base.PARAMS, COORDS=base.COORDS, build=lambda p: modify(*base.build(p)))
    return m

CONTROLS = {
    'BMPV, gauge field scaled by 1.01': broken('bmpv', lambda X, g, A, l: (X, g, [a * sp.Rational(101, 100) for a in A], l)),
    'black string, magnetic charge coefficient 1 instead of sqrt(3)/2': broken('black-string', lambda X, g, A, l: (X, g, [a * 2 / sp.sqrt(3) for a in A], l)),
    'black ring, extra term in A_phi': broken('black-ring', lambda X, g, A, l: (X, g, A[:4] + [A[4] + sp.sqrt(3) / 12 * (1 + xr)], l)),
    'Gibbons-Hawking construction, gauge field scaled by 1.01': broken('gh-timelike', lambda X, g, A, l: (X, g, [a * sp.Rational(101, 100) for a in A], l), loader=load_check),
    'AdS5, wrong radius in the field equation': broken('ads5', lambda X, g, A, l: (X, g, A, l * sp.Rational(11, 10))),
}

def main():
    bad = []
    for name, mod in CONTROLS.items():
        w = run_solution(mod, nparam=1, npts=2)
        best = float(min(max(w[1]), max(w[-1])))
        status = 'rejected' if best > 1e-10 else 'NOT REJECTED'
        print(f'{status:13s} {name}: smallest residual {best:.1e}')
        if best <= 1e-10:
            bad.append(name)
    raise SystemExit(1 if bad else 0)

if __name__ == '__main__':
    main()
