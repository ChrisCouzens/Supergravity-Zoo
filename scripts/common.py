import json, pathlib, sys
import yaml

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

def load_yaml(path):
    with open(path, encoding='utf-8') as fh:
        return yaml.safe_load(fh)

def solution_ids():
    return sorted(p.name for p in (ROOT / 'solutions').iterdir() if (p / 'record.yaml').exists())

def load_classifications():
    d = ROOT / 'classifications'
    return {p.stem: load_yaml(p) for p in sorted(d.glob('*.yaml'))} if d.exists() else {}

def load_ads():
    """AdS classifications by dimension, one file per theory: ads/<theory>.yaml."""
    d = ROOT / 'ads'
    return {p.stem: load_yaml(p) for p in sorted(d.glob('*.yaml'))} if d.exists() else {}

def item_checks(item):
    """Checks attached to a classification case or subclass ('check' or 'checks')."""
    return ([item['check']] if item.get('check') else []) + list(item.get('checks', []))

def classification_checks():
    """(check id, declared orientation, label) for every check named in classifications/*.yaml."""
    out = []
    for th, c in load_classifications().items():
        for case in c.get('cases', []):
            for item in [case] + case.get('subclasses', []):
                for chk in item_checks(item):
                    out.append((chk['id'], chk['orientation'], f"{th}/{case['id']}" + ('' if item is case else '/' + item['id'])))
    return out

def load_records():
    return {sid: load_yaml(ROOT / 'solutions' / sid / 'record.yaml') for sid in solution_ids()}
