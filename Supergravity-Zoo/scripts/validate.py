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
    for e in errors:
        print('ERROR', e)
    print(f'{len(recs)} records checked, {len(errors)} problems')
    sys.exit(1 if errors else 0)

if __name__ == '__main__':
    main()
