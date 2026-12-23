"""Build the static site into _site/ from the data files.

Only what a reader of the site needs is published. The working record (check files, residuals, dates,
status notes, transcription notes) stays in the repository; public_* below decides what is dropped.

    python scripts/build.py [--results results/verification.json] [--repo URL]
"""
import argparse, copy, datetime, json, os, re, shutil
from common import ROOT, load_yaml, load_records, load_classifications, load_ads, item_checks
import export

FIVE = '5d-minimal.html'
FIVE_TEXT = ('Black holes, black rings, strings, waves and vacua of the ungauged and gauged theories, '
             'with a map of how they reduce to one another and the general form of every supersymmetric solution.')

def public_results(results, ids):
    """Per solution: did the field equations hold, supercharges found, surviving supercharges of quotients."""
    out = {}
    for k, v in results.items():
        if k in ids:
            out[k] = {'status': v.get('status'), 'supercharges_found': v.get('supercharges_found')}
            if v.get('quotients'):
                out[k]['quotients'] = [{q: e[q] for q in ('label', 'orientation', 'surviving')} for e in v['quotients']]
    return out

def public_classifications(classes, results):
    classes = copy.deepcopy(classes)
    for c in classes.values():
        for case in c.get('cases', []):
            for item in [case] + case.get('subclasses', []):
                chks = item_checks(item)
                item['verified'] = bool(chks) and all(results.get('check:' + k['id'], {}).get('status') == 'pass' for k in chks)
                for k in ('status', 'check', 'checks'):
                    item.pop(k, None)
    return classes

def public_ads(ads):
    ads = copy.deepcopy(ads)
    ads.pop('status', None)
    for d in ads.get('dimensions', []):
        for c in d.get('cases', []):
            c.pop('status', None)
            for x in c.get('solutions', []):
                x['verified'] = bool(x.pop('check', None))
                x.pop('checked', None)
                # True only when the count itself (not a local count before a quotient) equals the listed number.
                m = re.match(r'(\d+)\b', str(x.pop('susy_counted', '')))
                x['susy_verified'] = bool(m) and m.group(1) == str(x['supercharges'])
    return ads

def public_conditions(c):
    return {k: v for k, v in c.items() if k not in ('status', 'schema')}

def used_references(refs, *objs):
    """The references cited in objs: listed by key, or as [KEY] / [KEY1, KEY2] in prose."""
    found = set()
    def walk(o):
        if isinstance(o, dict):
            for v in o.values(): walk(v)
        elif isinstance(o, list):
            for v in o: walk(v)
        elif isinstance(o, str):
            found.add(o)
            for m in re.finditer(r'\[([^\[\]]+)\]', o):
                found.update(re.split(r'[,;] ?', m.group(1)))
    walk(list(objs))
    return {k: v for k, v in refs.items() if k in found}

def atlas(ads_all, order):
    """Overview shown at the top of the home page: classification status and number of solutions, by theory and dimension."""
    rows = []
    for t in order:
        a = ads_all[t]
        cells = {str(d['n']): {'id': d['id'], 'status': d['status'], 'text': d['status_text'],
                               'count': sum(len(c.get('solutions', [])) for c in d.get('cases', []))}
                 for d in a['dimensions']}
        rows.append({'name': a['page']['tab'].replace('AdS in ', ''), 'file': a['page']['file'] + '.html', 'cells': cells})
    return rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', default=str(ROOT / 'results' / 'verification.json'))
    ap.add_argument('--repo', default=os.environ.get('ZOO_REPO_URL', 'https://github.com/ChrisCouzens/Supergravity-Zoo'))
    ap.add_argument('--out', default=str(ROOT / '_site'))
    a = ap.parse_args()
    recs = load_records()
    try:
        results = json.load(open(a.results))
    except FileNotFoundError:
        print('No verification results found; entries will show as not yet run.')
        results = {}
    refs = load_yaml(ROOT / 'references.yaml')
    classes = public_classifications(load_classifications(), results)
    build = {'date': datetime.date.today().isoformat(), 'repo': a.repo}
    data = {
        'solutions': list(recs.values()),
        'references': used_references(refs, list(recs.values()), classes),
        'theories': {k: v for k, v in load_yaml(ROOT / 'theories.yaml').items() if k in classes},
        'classifications': classes,
        'results': public_results(results, recs),
        'build': build,
    }
    # Keep the solution order stable and meaningful: by theory, then the order in ORDER if present.
    order = (ROOT / 'solutions' / 'ORDER').read_text().split() if (ROOT / 'solutions' / 'ORDER').exists() else []
    data['solutions'].sort(key=lambda r: (order.index(r['id']) if r['id'] in order else len(order), r['id']))
    # Page tabs: the 5d page, then one tab per ads/<theory>.yaml (M-theory, IIB, IIA first).
    ads_all = load_ads()
    pref = ['m-theory', 'iib', 'iia']
    ads_order = sorted(ads_all, key=lambda t: (pref.index(t) if t in pref else len(pref), t))
    blob = json.dumps(data, ensure_ascii=False).replace('</', '<\\/')
    pages = [('index.html', 'Home'), (FIVE, '5d minimal')] + [(ads_all[t]['page']['file'] + '.html', ads_all[t]['page']['tab']) for t in ads_order]
    def tabs(current):
        links = ''.join(f'<a href="{f}"' + (' aria-current="page"' if f == current else '') + f'>{l}</a>' for f, l in pages)
        return f'<nav class="ptabs" aria-label="Theories">{links}</nav>'
    html = (ROOT / 'site' / 'template.html').read_text(encoding='utf-8').replace('__TABS__', tabs(FIVE)).replace('__DATA__', blob)
    out = __import__('pathlib').Path(a.out)
    (out / 'api').mkdir(parents=True, exist_ok=True)
    (out / FIVE).write_text(html, encoding='utf-8')
    (out / 'api' / 'solutions.json').write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding='utf-8')
    (out / '.nojekyll').write_text('')
    shutil.copyfile(ROOT / 'site' / 'style.css', out / 'style.css')
    print(f'Built {out / FIVE} with {len(recs)} solutions, {len(data["results"])} verification results.')
    n = export.write_all(out, data['solutions'], ads_all, refs, load_yaml(ROOT / 'theories.yaml'), results)
    print(f'Built {out / "data"}: {sum(n.values())} solution files.')
    # Home page: the overview grid and one entry per page.
    rows = atlas(ads_all, ads_order)
    home = {
        'atlas': rows,
        'five': {'file': FIVE, 'count': len(recs)},
        'sections': [{'file': FIVE, 'title': 'Five-dimensional minimal supergravity', 'text': FIVE_TEXT, 'count': len(recs)}]
                  + [{'file': r['file'], 'title': ads_all[t]['page']['title'], 'text': ads_all[t]['page']['blurb'],
                      'count': sum(c['count'] for c in r['cells'].values())} for t, r in zip(ads_order, rows)],
        'build': build,
    }
    html = (ROOT / 'site' / 'home.html').read_text(encoding='utf-8').replace('__TABS__', tabs('index.html')).replace('__DATA__', json.dumps(home, ensure_ascii=False).replace('</', '<\\/'))
    (out / 'index.html').write_text(html, encoding='utf-8')
    # AdS-by-dimension pages, one per ads/<theory>.yaml.
    theories = load_yaml(ROOT / 'theories.yaml')
    # Supersymmetry conditions transcribed from the classification papers: ads/conditions/<theory>/*.json.
    code = {'m-theory': '11d'}
    conds = {}
    cdir = ROOT / 'ads' / 'conditions'
    for f in sorted(cdir.glob('*/*.json')) if cdir.exists() else []:
        c = public_conditions(json.loads(f.read_text(encoding='utf-8')))
        public = json.dumps(c, ensure_ascii=False, indent=1)
        c['file'] = f'conditions/{f.parent.name}/{f.name}'
        conds.setdefault(f.parent.name, []).append(c)
        (out / 'conditions' / f.parent.name).mkdir(parents=True, exist_ok=True)
        (out / 'conditions' / f.parent.name / f.name).write_text(public, encoding='utf-8')
    def conditions_for(th):
        mine = list(conds.get(th, []))
        have = {c['reference'] for c in mine}
        for other, lst in conds.items():
            if other == th:
                continue
            for c in lst:
                for a in c.get('also') or []:
                    if a.get('theory') == code.get(th, th) and c['reference'] not in have and not (ROOT / 'ads' / 'conditions' / th / (c['reference'] + '.json')).exists():
                        mine.append(dict(c, ads=a.get('ads') or c.get('ads'), cross=a.get('note', '')))
                        have.add(c['reference'])
        return mine
    for th in ads_order:
        ads = public_ads(ads_all[th])
        cond = conditions_for(th)
        theory = {k: v for k, v in theories.get(ads.get('theory', th), {}).items() if not k.endswith('_status')}
        page = {
            'ads': ads,
            'theory': theory,
            'references': used_references(refs, ads, cond),
            'build': build,
            'conditions': cond,
        }
        blob = json.dumps(page, ensure_ascii=False).replace('</', '<\\/')
        name = ads['page']['file']
        html = (ROOT / 'site' / 'ads.html').read_text(encoding='utf-8').replace('__TABS__', tabs(name + '.html')).replace('__TITLE__', ads['page']['title']).replace('__DATA__', blob)
        (out / f'{name}.html').write_text(html, encoding='utf-8')
        (out / 'api' / f'{name}.json').write_text(json.dumps(page, ensure_ascii=False, indent=1), encoding='utf-8')
        print(f'Built {out / (name + ".html")}: {len(ads.get("dimensions", []))} AdS dimensions, {len(cond)} condition files.')

if __name__ == '__main__':
    main()
