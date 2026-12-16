"""Check the equations of motion for some or all solutions.

    python scripts/verify.py                 # all solutions and classification checks
    python scripts/verify.py bmpv black-ring # selected solutions
    python scripts/verify.py check:null-a0   # one classification check

Writes results/verification.json and exits non-zero if any solution fails, or if the
orientation that works differs from the one its record.yaml declares.
"""
import argparse, datetime, json, time
import importlib.util
from common import ROOT, load_records, classification_checks
from zoo.helpers import load_solution
from zoo.check import run_solution

TOL = 1e-30

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ids', nargs='*')
    ap.add_argument('--nparam', type=int, default=2, help='random parameter draws per solution')
    ap.add_argument('--npts', type=int, default=3, help='random points per parameter draw')
    ap.add_argument('--out', default=str(ROOT / 'results' / 'verification.json'))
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
            want = checks[sid][0]
        else:
            mod = load_solution(sid)
            want = recs[sid]['orientation']['sign']
        worst = run_solution(mod, nparam=a.nparam, npts=a.npts)
        ok = [s for s in (1, -1) if worst[s][0] < TOL and worst[s][1] < TOL]
        expected = [1, -1] if want == 'either' else [want]
        passed = all(s in ok for s in expected)
        sig = expected[0]
        results[sid] = {
            'status': 'pass' if passed else 'fail',
            'residual': float(max(worst[sig])),
            'residual_einstein': float(worst[sig][0]),
            'residual_maxwell': float(worst[sig][1]),
            'orientations_ok': ok,
            'orientation_declared': want,
            'samples': a.nparam * a.npts,
            'seconds': round(time.time() - t0, 1),
            'date': today,
            'checker': 'zoo.check (pointwise, 50 digits)',
        }
        print(f"{'PASS' if passed else 'FAIL'}  {sid:30s} residual {results[sid]['residual']:.1e}  orientations ok {ok}  ({results[sid]['seconds']} s)", flush=True)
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
