"""Check every record against the schema and cross-references (theories, references, relations)."""
import sys
import jsonschema
from common import ROOT, load_yaml, load_records

def main():
    schema = load_yaml(ROOT / 'schema' / 'record.schema.json')
    theories = load_yaml(ROOT / 'theories.yaml')
    refs = load_yaml(ROOT / 'references.yaml')
    recs = load_records()
    errors = []
    for sid, rec in recs.items():
        for e in jsonschema.Draft202012Validator(schema).iter_errors(rec):
            errors.append(f'{sid}: {"/".join(map(str, e.path)) or "(record)"}: {e.message}')
        if rec.get('id') != sid:
            errors.append(f'{sid}: id "{rec.get("id")}" does not match folder name')
        if rec.get('theory') not in theories:
            errors.append(f'{sid}: unknown theory "{rec.get("theory")}"')
        for k in rec.get('references', []):
            if k not in refs:
                errors.append(f'{sid}: reference "{k}" not in references.yaml')
        for rel in rec.get('relations', []):
            if rel['target'] not in recs:
                errors.append(f'{sid}: relation target "{rel["target"]}" does not exist')
        if not (ROOT / 'solutions' / sid / rec.get('code', 'solution.py')).exists():
            errors.append(f'{sid}: code file missing')
    # Relations: no self-loops, no duplicates, and the 'reduces to' graph should have no cycles.
    edges = {(sid, rel['target'], rel['kind']) for sid, rec in recs.items() for rel in rec.get('relations', [])}
    for sid, rec in recs.items():
        seen = set()
        for rel in rec.get('relations', []):
            if rel['target'] == sid:
                errors.append(f'{sid}: relation to itself')
            key = (rel['target'], rel['kind'])
            if key in seen:
                errors.append(f'{sid}: duplicate relation to {rel["target"]} ({rel["kind"]})')
            seen.add(key)
    adj = {}
    for a, b, k in edges:
        if k not in ('duality', 'related', 'uplift'):
            adj.setdefault(a, set()).add(b)
    state = {}
    def dfs(n, path):
        state[n] = 1
        for m in adj.get(n, ()):
            if state.get(m) == 1:
                errors.append('cycle in relations: ' + ' -> '.join(path + [n, m]))
            elif m not in state:
                dfs(m, path + [n])
        state[n] = 2
    for n in list(adj):
        if n not in state:
            dfs(n, [])
    for e in errors:
        print('ERROR', e)
    print(f'{len(recs)} records checked, {len(errors)} problems')
    sys.exit(1 if errors else 0)

if __name__ == '__main__':
    main()
