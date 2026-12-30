"""Check every record against the schema and cross-references (theories, references, relations)."""
import sys
import jsonschema
import re
from common import ROOT, load_yaml, load_records, load_classifications, load_ads, item_checks
from ads_metadata import enrich_ads

def main():
    schema = load_yaml(ROOT / 'schema' / 'record.schema.json')
    theories = load_yaml(ROOT / 'theories.yaml')
    refs = load_yaml(ROOT / 'references.yaml')
    recs = load_records()
    bib = set(re.findall(r'^@\w+\{([^,]+),', (ROOT / 'references.bib').read_text(encoding='utf-8'), re.M))
    classes = load_classifications()
    errors = []
    for k, r in refs.items():
        if not r.get('inspire') or r.get('texkey') not in bib:
            errors.append(f'references.yaml: {k}: no INSPIRE record; run python scripts/fetch_inspire.py')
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
        cl = rec.get('classification')
        if cl:
            cases = {c['id'] for c in classes.get(rec.get('theory'), {}).get('cases', [])}
            if cl['case'] not in cases:
                errors.append(f'{sid}: classification case "{cl["case"]}" not in classifications/{rec.get("theory")}.yaml')
        if not (ROOT / 'solutions' / sid / rec.get('code', 'solution.py')).exists():
            errors.append(f'{sid}: code file missing')
    for th, c in classes.items():
        if th not in theories:
            errors.append(f'classifications/{th}.yaml: unknown theory')
        for k in c.get('references', []):
            if k not in refs:
                errors.append(f'classifications/{th}.yaml: reference "{k}" not in references.yaml')
        for sid in c.get('maximal', {}).get('solutions', []):
            if sid not in recs:
                errors.append(f'classifications/{th}.yaml: maximal solution "{sid}" does not exist')
        for case in c.get('cases', []):
            for item in [case] + case.get('subclasses', []):
                for chk in item_checks(item):
                    if not (ROOT / 'classifications' / 'checks' / (chk['id'] + '.py')).exists():
                        errors.append(f'classifications/{th}.yaml: check file {chk["id"]}.py missing')
    # AdS classifications by dimension: theory known, every reference key exists.
    def cited(text):  # [KEY] or [KEY1, KEY2] in prose; only tokens shaped like keys (e.g. GuP14)
        return [k for m in re.finditer(r'\[([A-Za-z0-9]+(?:, ?[A-Za-z0-9]+)*)\]', str(text or ''))
                for k in re.split(r', ?', m.group(1)) if re.fullmatch(r'[A-Za-z]+[0-9]{2}[a-z]?', k)]
    ads_all = load_ads()
    try:
        ads_all = enrich_ads(ads_all, refs)
    except (ValueError, jsonschema.ValidationError) as exc:
        errors.append(f'AdS metadata: {exc.message if isinstance(exc, jsonschema.ValidationError) else exc}')
    for th, ads in ads_all.items():
        where = f'ads/{th}.yaml'
        if ads.get('theory') not in theories:
            errors.append(f'{where}: unknown theory "{ads.get("theory")}"')
        for k in ('file', 'tab', 'title', 'blurb'):
            if not ads.get('page', {}).get(k):
                errors.append(f'{where}: page.{k} missing')
        listed = list(ads.get('counting', {}).get('references', []))
        prose = [ads.get('summary'), ads.get('status'), ads.get('ansatz_notes'), ads.get('counting', {}).get('text'), ads.get('theory_section', {}).get('lead'), ads.get('theory_section', {}).get('fields')]
        for g in ads.get('general', []):
            listed += g.get('references', []); prose.append(g.get('text'))
        ids = set()
        for d in ads.get('dimensions', []):
            if d['id'] in ids:
                errors.append(f'{where}: duplicate dimension id {d["id"]}')
            ids.add(d['id'])
            if d.get('status') not in ('none', 'classified', 'partial'):
                errors.append(f'{where}: {d["id"]}: status must be none, classified or partial')
            listed += d.get('references', []); prose.append(d.get('summary'))
            for g in d.get('gaps', []):
                if g.get('kind') not in ('open', 'unchecked'):
                    errors.append(f'{where}: {d["id"]}: gap kind must be open or unchecked')
                prose.append(g.get('text'))
            for c in d.get('cases', []):
                listed += c.get('references', []); prose += [c.get('summary'), c.get('notes'), c.get('status'), c.get('source')]
                for x in c.get('solutions', []):
                    listed += x.get('references', []); prose += [x.get('notes'), x.get('checked'), x.get('correction')]
                    for k in ('id', 'name', 'supercharges', 'fields'):
                        if k not in x:
                            errors.append(f'{where}: {d["id"]}: solution missing {k}')
                    if x.get('check') and not (ROOT / x['check']).exists():
                        errors.append(f'{where}: {d["id"]}: {x.get("id")}: check file {x["check"]} not found')
            for e in d.get('examples', []):
                listed += e.get('references', [])
        for k in sorted(set(listed) | {k for t in prose for k in cited(t)}):
            if k not in refs:
                errors.append(f'{where}: reference "{k}" not in references.yaml')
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
