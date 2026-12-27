"""Check the eleven-dimensional supergravity equations of motion for solutions given as JSON.

    python scripts/check_iib.py m11/examples/ads7xs4.json
    python scripts/check_iib.py m11/examples/*.json m11/controls/*.json
    python scripts/check_iib.py sol.json --nparam 3 --npts 3 --out results/m11.json

A file holds one solution, a list of solutions, or {"solutions": [...]}. The format and the conventions
are described in m11/README.md and at the top of zoo/m11.py. For each solution the script reports, for
both orientations sigma = sign(eps_{0..10}) in the solution's coordinate order, the worst residual of every
equation (relative to the size of its largest term), and whether the result matches the solution's
"expect" field ("pass" by default; negative controls say "fail"). Exits non-zero if any result is
unexpected.
"""
import argparse, json, pathlib, sys, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from ads_verification import provenance
import mpmath as mp
from zoo.m11 import load_json, load_solution, check_solution, passes, TOL


def fmt(res, size):
    r = res / max(1, size)
    return '0' if r == 0 else mp.nstr(r, 2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='+')
    ap.add_argument('--nparam', type=int, default=2, help='random parameter draws (default 2)')
    ap.add_argument('--npts', type=int, default=2, help='random points per draw (default 2)')
    ap.add_argument('--seed', type=int, default=7)
    ap.add_argument('--out', help='write the results as JSON to this file')
    ap.add_argument('--derivatives', choices=['auto', 'exact', 'numeric'],
                    help='override how the curvature is computed (default: as the file says, else auto)')
    a = ap.parse_args()
    unexpected, report = [], {}
    for path in a.files:
        for spec in load_json(path):
            t0 = time.time()
            sol = load_solution(spec)
            if a.derivatives:
                sol['derivatives'] = a.derivatives
            worst = check_solution(sol, a.nparam, a.npts, a.seed)
            mode = worst.pop('mode')
            ok = [s for s in (1, -1) if passes(worst[s])]
            want = sol['orientation']
            if sol['expect'] == 'fail':
                good = not ok
            else:
                good = bool(ok) and (want == 'either' or want in ok)
            eqs = list(worst[1])
            print(f"\n{sol['name']}  ({path}, {time.time() - t0:.0f} s, {mode} curvature"
                  + (f", {len(sol['odes'])} ODE system(s)" if sol['odes'] else '') + ')')
            print(f"  {'equation':<16}{'sigma=+1':>12}{'sigma=-1':>12}")
            for k in eqs:
                print(f"  {k:<16}{fmt(*worst[1][k]):>12}{fmt(*worst[-1][k]):>12}")
            verdict = ('passes with sigma = ' + ' and '.join(f'{s:+d}' for s in ok)) if ok else 'fails'
            print(f"  -> {verdict}; expected {sol['expect']}"
                  + ('' if want == 'either' or sol['expect'] == 'fail' else f' with sigma = {want:+d}')
                  + ('' if good else '   <-- UNEXPECTED'))
            if not good:
                unexpected.append(sol['name'])
            report[sol['name']] = {
                **provenance(path, 'zoo/m11.py'), 'expect': sol['expect'], 'passes_with_sigma': ok, 'as_expected': good,
                'curvature': mode, 'ode_systems': len(sol['odes']),
                'residuals': {str(s): {k: float(r / max(1, z)) for k, (r, z) in worst[s].items()} for s in (1, -1)},
                'tolerance': float(TOL), 'nparam': a.nparam, 'npts': a.npts, 'seed': a.seed}
    if a.out:
        json.dump(report, open(a.out, 'w'), indent=1)
    print(f"\n{len(report)} solutions checked; {len(unexpected)} unexpected" + (': ' + ', '.join(unexpected) if unexpected else ''))
    sys.exit(1 if unexpected else 0)


if __name__ == '__main__':
    main()
