"""Fix the sign conventions S1, S2, S3 of zoo/iia.py on the calibration solutions."""
import itertools, pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from zoo import iia
specs = iia.load_json('iia/examples/calibration.json')
for signs in itertools.product((1, -1), repeat=3):
    ok = True
    for spec in specs:
        w = iia.check_solution(iia.load_solution(spec), 1, 1, 3, signs=signs); w.pop('mode')
        ok &= any(iia.passes(w[s]) for s in (1, -1))
    print(signs, 'passes all' if ok else '')
