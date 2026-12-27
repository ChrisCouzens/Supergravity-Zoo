"""Count Killing spinors of the catalogued M-theory AdS solutions and compare with the listed counts.

    python scripts/count_m11_susy.py                 # all solutions in ads/m-theory.yaml
    python scripts/count_m11_susy.py ads7xs4 abjm    # selected ids

For each solution the gamma-matrix sign is the orientation sigma recorded in its JSON file (calibrated:
REP = sigma, see zoo/killing11.py); 'either' means both are tried and the larger kernel is reported.
The count is the dimension of the kernel of the supercovariant curvature at a random point, an upper
bound on the number of supercharges that is attained in every calibration case. Results are merged into
results/m11-susy.json.
"""
import json, pathlib, re, sys, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from ads_verification import provenance
import yaml
from zoo.killing11 import count_json
from zoo import m11
ROOT = pathlib.Path(__file__).resolve().parent.parent
ads = yaml.safe_load(open(ROOT / 'ads' / 'm-theory.yaml'))
sols = [s for d in ads['dimensions'] for c in d['cases'] for s in c.get('solutions', [])]
want = set(sys.argv[1:])
out_path = ROOT / 'results' / 'm11-susy.json'
res = json.load(open(out_path)) if out_path.exists() else {}
for s in sols:
    if want and s['id'] not in want:
        continue
    spec = m11.load_json(ROOT / s['check'])[0]
    o = spec.get('orientation', 'either')
    t = time.time()
    ks = {sg: count_json(ROOT / s['check'], sg)[0] for sg in ((1, -1) if o == 'either' else (o,))}
    k = max(ks.values())
    listed = re.match(r'\s*(\d+)', str(s['supercharges']))
    listed = int(listed.group(1)) if listed else None
    res[s['id']] = {**provenance(ROOT / s['check'], 'zoo/killing11.py'), 'method': 'curvature_kernel', 'kernel': k, 'by_sigma': {str(a): b for a, b in ks.items()}, 'listed': s['supercharges']}
    flag = '' if listed == k else '   <-- differs from listed'
    print(f"{s['id']:<28} counted {k:>2}  listed {s['supercharges']}{flag}  ({time.time()-t:.0f} s)", flush=True)
    json.dump(res, open(out_path, 'w'), indent=1)
