"""Sanity checks for ads/conditions/*/*.json: required keys, theory/dir agreement, LaTeX brace balance, eq labels."""
import json, pathlib, re, sys
REPO = pathlib.Path(__file__).resolve().parent.parent
ROOT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / 'ads' / 'conditions'
try:
    import yaml
    REFS = yaml.safe_load((REPO / 'references.yaml').read_text())
except Exception:
    REFS = None
DIR_THEORY = {'m-theory': '11d', 'iib': 'iib', 'iia': 'iia'}
REQ = ['schema', 'id', 'reference', 'arxiv', 'title', 'theory', 'ads', 'supersymmetry', 'scope', 'conventions', 'ansatz', 'conditions', 'sufficiency', 'source']
bad = 0
def walk(o, path):
    global bad
    if isinstance(o, dict):
        if 'latex' in o and o['latex'] is not None:
            s = re.sub(r'\\[{}]', '', o['latex'])
            if s.count('{') != s.count('}'):
                print(f'{path}: unbalanced braces in {o.get("eq")}'); bad += 1
            if not re.match(r'^(\(|-|Table)', str(o.get('eq', ''))):
                print(f'{path}: odd eq label {o.get("eq")!r}'); bad += 1
        for k, v in o.items(): walk(v, f'{path}.{k}')
    elif isinstance(o, list):
        for i, v in enumerate(o): walk(v, f'{path}[{i}]')
n = 0
for p in sorted(ROOT.glob('*/*.json')):
    d = json.loads(p.read_text()); n += 1
    miss = [k for k in REQ if k not in d]
    if miss: print(p, 'missing', miss); bad += 1
    if d['theory'] != DIR_THEORY[p.parent.name]: print(p, 'theory mismatch'); bad += 1
    if d['id'] != f'{p.parent.name}/{p.stem}': print(p, 'id mismatch'); bad += 1
    if REFS is not None:
        r = REFS.get(d['reference'])
        if r is None: print(p, 'reference not in references.yaml'); bad += 1
        elif str(r.get('arxiv')) != d['arxiv']: print(p, 'arXiv id differs from references.yaml'); bad += 1
    walk(d, str(p.relative_to(ROOT)))
print(f'{n} files checked, {bad} problems')
sys.exit(1 if bad else 0)
