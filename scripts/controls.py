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

def rn_general(m, q):
    """Reissner-Nordstrom in Schwarzschild-like coordinates: solves the field equations for all m, q;
    supersymmetric only when m = |q| (with the sign of q fixed by the sign of A)."""
    from zoo.helpers import t, r, th, ph, ps, flat_euler, rr, ANGLES, s3
    V = 1 - 2 * m / r**2 + q**2 / r**4
    def build(p):
        g = sp.zeros(5); g[0, 0] = -V; g[1, 1] = 1 / V
        h = flat_euler()
        for a in (1, 2, 3):
            for b in (1, 2, 3):
                g[a + 1, b + 1] = h[a, b]
        return [t, r, th, ph, ps], g, [s3 / 2 * q / r**2, 0, 0, 0, 0], None
    return types.SimpleNamespace(PARAMS={}, COORDS={r: rr('2.2', 4), **ANGLES}, build=build)

def cclp_off_bps():
    base = load_solution('cclp-susy')
    def build(p):
        a, b, gg, q = p['a'], p['b'], p['g'], p['q']
        return base.cclp(a, b, gg, q, q * (1 + a * gg + b * gg) * sp.Rational(11, 10))
    return types.SimpleNamespace(PARAMS=base.PARAMS, COORDS=base.COORDS, build=build)

SUSY_CONTROLS = {   # name: (module, orientation, expected supercharges)
    'non-extremal Reissner-Nordstrom (m = 7/5, q = 1)': (lambda: rn_general(sp.Rational(7, 5), 1), 'either', 0),
    'Reissner-Nordstrom with m = -q (positive control)': (lambda: rn_general(1, -1), 'either', 4),
    'CCLP with m 10% above the supersymmetric value': (cclp_off_bps, 1, 0),
}

def main():
    from zoo.killing import count_supercharges
    from zoo.check import run_solution as _rs
    bad = []
    for name, (mk, orient, want) in SUSY_CONTROLS.items():
        mod = mk()
        w = _rs(mod, nparam=1, npts=1)
        eom_ok = min(max(w[1]), max(w[-1])) < 1e-30
        n, _ = count_supercharges(mod, orient, nparam=1, npts=1)
        ok = eom_ok and n == want
        print(f"{'ok' if ok else 'WRONG':13s} {name}: solves EOM {eom_ok}, supercharges {n} (expected {want})")
        if not ok:
            bad.append(name)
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
