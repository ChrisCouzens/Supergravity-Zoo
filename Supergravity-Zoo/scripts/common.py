import json, pathlib, sys
import yaml

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

def load_yaml(path):
    with open(path, encoding='utf-8') as fh:
        return yaml.safe_load(fh)

def solution_ids():
    return sorted(p.name for p in (ROOT / 'solutions').iterdir() if (p / 'record.yaml').exists())

def load_records():
    return {sid: load_yaml(ROOT / 'solutions' / sid / 'record.yaml') for sid in solution_ids()}
