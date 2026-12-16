"""Check the equations of motion for some or all solutions.

    python scripts/verify.py                 # all solutions and classification checks
    python scripts/verify.py bmpv black-ring # selected solutions
    python scripts/verify.py check:null-a0   # one classification check

Two checks per entry: the equations of motion (zoo.check) and the number of Killing spinors
(zoo.killing). Writes results/verification.json and exits non-zero if any solution fails the field
equations, if the orientation that works differs from the one its record.yaml declares, or if the
number of supercharges found differs from the record. Use --no-susy for a quick run.
"""
import argparse, datetime, json, time
import importlib.util
from common import ROOT, load_records, classification_checks
from zoo.helpers import load_solution
from zoo.check import run_solution
from zoo.killing import count_supercharges
from zoo.quotients import charges, surviving
import mpmath as mp, sympy as sp

TOL = 1e-30

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ids', nargs='*')
    ap.add_argument('--nparam', type=int, default=2, help='random parameter draws per solution')
    ap.add_argument('--npts', type=int, default=3, help='random points per parameter draw')
    ap.add_argument('--out', default=str(ROOT / 'results' / 'verification.json'))
    ap.add_argument('--no-susy', action='store_true', help='skip the Killing spinor count')
    a = ap.parse_args()
    recs = load_records()
    checks = {'check:' + cid: (orient, label) for cid, orient, label in classification_checks()}
    ids = a.ids or (list(recs) + list(checks))
    out_path = ROOT / a.out if not a.out.startswith('/') else a.out
    try:
        results = json.load(open(out_path))
    except (FileNotFoundError, ValueError):
        results = {}
    failed = []
    today = datetime.date.today().isoformat()
    for sid in ids:
        t0 = time.time()
        if sid.startswith('check:'):
            path = ROOT / 'classifications' / 'checks' / (sid[6:] + '.py')
            spec = importlib.util.spec_from_file_location('zoo_check_' + sid[6:].replace('-', '_'), path)
            mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
            want = checks[sid][0]; susy_expected = getattr(mod, 'SUPERCHARGES', None)
        else:
            mod = load_solution(sid)
            want = recs[sid]['orientation']['sign']
            susy_expected = recs[sid]['supercharges']['preserved']
        smp = getattr(mod, 'SAMPLES', {})
        worst = run_solution(mod, *smp.get('eom', (a.nparam, a.npts)))
        ok = [s for s in (1, -1) if worst[s][0] < TOL and worst[s][1] < TOL]
        expected = [1, -1] if want == 'either' else [want]
        passed = all(s in ok for s in expected)
        sig = expected[0]
        extra = None
        if hasattr(mod, 'extra'):
            import random as _r
            extra = float(mod.extra(_r.Random(5)))
            if not extra < TOL:
                passed = False
        susy = None
        if not a.no_susy and passed:
            susy, gap = count_supercharges(mod, want, *smp.get('susy', (2, 2)))
            if susy_expected is not None and susy != susy_expected:
                passed = False
        quot = None
        if not a.no_susy and passed and not sid.startswith('check:') and recs[sid].get('quotients'):
            import random as _r
            quot = []
            for qd in recs[sid]['quotients']:
                Rq = _r.Random(3)
                prm = {k: gen(Rq) for k, gen in mod.PARAMS.items()}
                Xq = mod.build(prm)[0]
                ptq = [mod.COORDS[x](Rq) for x in Xq]
                coord = next(x for x in Xq if str(x) == qd['coord'])
                period = mp.mpf(qd['period'].replace('pi', '')) * mp.pi
                for o in qd['orientations']:
                    lam = charges(mod, o, coord, prm, ptq)
                    quot.append({'label': qd['label'], 'orientation': o, 'lambdas': [round(l.real, 12) for l in lam],
                                 'surviving': {str(p_): surviving(lam, period / p_) for p_ in range(1, 9)}})
        results[sid] = {
            'status': 'pass' if passed else 'fail',
            'residual': float(max(worst[sig])),
            'residual_einstein': float(worst[sig][0]),
            'residual_maxwell': float(worst[sig][1]),
            'orientations_ok': ok,
            'orientation_declared': want,
            'extra_residual': extra,
            'quotients': quot if quot is not None else results.get(sid, {}).get('quotients'),
            'supercharges_found': susy if susy is not None else results.get(sid, {}).get('supercharges_found'),
            'samples': a.nparam * a.npts,
            'seconds': round(time.time() - t0, 1),
            'date': today,
            'checker': 'zoo.check (pointwise, 50 digits)',
        }
        sc = '' if susy is None else f'  supercharges {susy}' + ('' if susy_expected is None else f' (record {susy_expected})')
        print(f"{'PASS' if passed else 'FAIL'}  {sid:30s} residual {results[sid]['residual']:.1e}  orientations ok {ok}{sc}  ({results[sid]['seconds']} s)", flush=True)
        if not passed:
            failed.append(sid)
    out_path = __import__('pathlib').Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    json.dump({k: results[k] for k in sorted(results)}, open(out_path, 'w'), indent=1)
    if failed:
        print('Failed:', ', '.join(failed))
    raise SystemExit(1 if failed else 0)

if __name__ == '__main__':
    main()
