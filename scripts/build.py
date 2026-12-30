"""Build the static site into _site/ from the data files.

Only what a reader of the site needs is published. The working record (check files, residuals,
status notes, transcription notes) stays in the repository; public_* below decides what is dropped.

    python scripts/build.py [--results results/verification.json] [--repo URL]
"""
import argparse, copy, datetime, json, os, re, shutil
from common import ROOT, load_yaml, load_records, load_classifications, load_ads, item_checks
import export
from ads_verification import Evidence
from ads_metadata import enrich_ads
from literature import build_catalogue

FIVE = '5d-minimal.html'
FIVE_TEXT = ('Black holes, black rings, strings, waves and vacua of the ungauged and gauged theories, '
             'with a map of how they reduce to one another and the general form of every supersymmetric solution.')

def load_references():
    """references.yaml, each entry with its INSPIRE BibTeX record from references.bib."""
    refs = load_yaml(ROOT / 'references.yaml')
    bib = {m.group(1): e.strip() for e in re.split(r'\n(?=@)', (ROOT / 'references.bib').read_text(encoding='utf-8'))
           if (m := re.match(r'@\w+\{([^,]+),', e))}
    paper_ids = {p['arxiv'] for p in json.loads((ROOT / 'literature' / 'catalogue.json').read_text())['papers']}
    for r in refs.values():
        if r.get('arxiv') in paper_ids:
            r['literature_url'] = 'literature.html#paper-' + r['arxiv'].replace('/', '_')
        if r.get('texkey') in bib:
            r['bibtex'] = bib[r['texkey']]
    return refs

def citation(site):
    """BibTeX for the Zoo itself, from CITATION.cff; the DOI is included once CITATION.cff has one."""
    c = load_yaml(ROOT / 'CITATION.cff')
    who = ' and '.join(f"{a['family-names']}, {a['given-names']}" for a in c['authors'])
    lines = [f'author = "{who}"', f'title = "{{{c["title"]}}}"', f'howpublished = "\\url{{{site}}}"', f'year = "{str(c["date-released"])[:4]}"']
    if c.get('doi'):
        lines.insert(2, f'doi = "{c["doi"]}"')
    return '@misc{SupergravityZoo,\n    ' + ',\n    '.join(lines) + '\n}'

def search_index(recs, ads_all, order, refs):
    """One entry per solution for the search on the home page."""
    def cited(keys):
        return ' '.join(' '.join([*refs[k]['authors'], refs[k]['title'], refs[k].get('arxiv', ''), k]) for k in keys or [] if k in refs)
    out = []
    for r in recs:
        n, of = r['supercharges']['preserved'], r['supercharges']['of']
        th = '5d minimal gauged supergravity' if 'ungauged' not in r['theory'] else '5d minimal supergravity'
        out.append({'id': r['id'], 'name': r['name'], 'aka': r.get('aka', ''), 'kind': r['type'], 'theory': '5d minimal', 'where': f"{th}, {r['type']}" if r['type'] != 'other' else th,
                    'url': f"{FIVE}#sol-{r['id']}", 'n': str(n), 'nText': f'{n} of {of}', 'frac': of // n, 'refs': cited(r['references'])})
    for t in order:
        a = ads_all[t]
        for d in a['dimensions']:
            for c in d.get('cases', []):
                for x in c.get('solutions', []):
                    n = str(x['supercharges'])
                    frac = {32: 1, 16: 2, 8: 4}.get(int(n), 8 if int(n) <= 4 else 0) if n.isdigit() else 0
                    out.append({'id': x['id'], 'name': x['name'], 'aka': '', 'kind': 'AdS' + str(d['n']), 'theory': a['page']['tab'].replace('AdS in ', ''),
                                'where': f"{a['page']['tab'].replace('AdS in ', '')}, {d['label']}, {c.get('display_name', c['name'])}", 'url': f"{a['page']['file']}.html#sol-{x['id']}",
                                'n': n, 'nText': n + ' of 32' if n.isdigit() else n, 'frac': frac,
                                'refs': cited(x.get('references')) + ' ' + json.dumps(x.get('global_properties', {}), ensure_ascii=False)})
    return out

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

def public_ads(ads, evidence):
    ads = copy.deepcopy(ads)
    ads.pop('status', None)
    for d in ads.get('dimensions', []):
        for c in d.get('cases', []):
            c.pop('status', None)
            # Historical prose flags are not verification evidence.
            c['form_verification'] = evidence.field_equations(c.pop('form_check', None))
            c['form_checked'] = c['form_verification']['status'] == 'pass'
            for x in c.get('solutions', []):
                x['verification'] = evidence.solution(x)
                x['verified'] = x['verification']['field_equations']['status'] == 'pass'
                x['susy_verified'] = False
                for key in ('check', 'checked', 'susy_counted'):
                    x.pop(key, None)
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
    ap.add_argument('--ads-results', action='append', help='AdS checker result JSON; repeat for shards (default: results/*.json)')
    ap.add_argument('--out', default=str(ROOT / '_site'))
    a = ap.parse_args()
    recs = load_records()
    try:
        results = json.load(open(a.results))
    except FileNotFoundError:
        print('No verification results found; entries will show as not yet run.')
        results = {}
    evidence = Evidence(a.ads_results if a.ads_results is not None else (ROOT / 'results').glob('*.json'))
    refs = load_references()
    classes = public_classifications(load_classifications(), results)
    owner, name = a.repo.rstrip('/').split('/')[-2:]
    build = {'date': datetime.date.today().isoformat(), 'repo': a.repo, 'site': f'https://{owner.lower()}.github.io/{name}/'}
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
    ads_all = enrich_ads(load_ads(), refs)
    pref = ['m-theory', 'iib', 'iia']
    ads_order = sorted(ads_all, key=lambda t: (pref.index(t) if t in pref else len(pref), t))
    blob = json.dumps(data, ensure_ascii=False).replace('</', '<\\/')
    pages = [('index.html', 'Home'), (FIVE, '5d minimal')] + [(ads_all[t]['page']['file'] + '.html', ads_all[t]['page']['tab']) for t in ads_order] + [('literature.html', 'Literature'), ('guide.html', 'Guide')]
    def tabs(current):
        links = ''.join(f'<a href="{f}"' + (' aria-current="page"' if f == current else '') + f'>{l}</a>' for f, l in pages)
        return f'<nav class="ptabs" aria-label="Theories">{links}</nav>'
    html = (ROOT / 'site' / 'template.html').read_text(encoding='utf-8').replace('__TABS__', tabs(FIVE)).replace('__DATA__', blob)
    out = __import__('pathlib').Path(a.out)
    (out / 'api').mkdir(parents=True, exist_ok=True)
    (out / FIVE).write_text(html, encoding='utf-8')
    (out / 'api' / 'solutions.json').write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding='utf-8')
    (out / '.nojekyll').write_text('')
    for f in ('style.css', 'common.js'):
        shutil.copyfile(ROOT / 'site' / f, out / f)
    (out / 'examples').mkdir(exist_ok=True)
    shutil.copyfile(ROOT / 'examples' / 'check_solution.ipynb', out / 'examples' / 'check_solution.ipynb')
    html = (ROOT / 'site' / 'guide.html').read_text(encoding='utf-8').replace('__TABS__', tabs('guide.html')).replace('__DATA__', json.dumps(build))
    (out / 'guide.html').write_text(html, encoding='utf-8')
    print(f'Built {out / FIVE} with {len(recs)} solutions, {len(data["results"])} verification results.')
    n = export.write_all(out, data['solutions'], ads_all, refs, load_yaml(ROOT / 'theories.yaml'), results, evidence)
    print(f'Built {out / "data"}: {sum(n.values())} solution files.')
    # INSPIRE metadata is committed; no local source files or network are needed to build.
    literature = build_catalogue(ads_all, data['solutions'], refs)
    (out / 'api' / 'literature.json').write_text(json.dumps(literature, ensure_ascii=False, indent=1), encoding='utf-8')
    literature_page = {**literature, 'build': build}
    html = (ROOT / 'site' / 'literature.html').read_text(encoding='utf-8').replace('__TABS__', tabs('literature.html')).replace('__DATA__', json.dumps(literature_page, ensure_ascii=False).replace('</', '<\\/'))
    (out / 'literature.html').write_text(html, encoding='utf-8')
    shutil.copyfile(ROOT / 'site' / 'literature.js', out / 'literature.js')
    (out / 'data' / 'literature.bib').write_text('\n\n'.join(p['bibtex'] for p in literature['papers']) + '\n', encoding='utf-8')
    print(f'Built literature.html with {len(literature["papers"])} papers.')
    # Home page: the overview grid and one entry per page.
    rows = atlas(ads_all, ads_order)
    home = {
        'atlas': rows,
        'index': search_index(data['solutions'], ads_all, ads_order, refs),
        'cite': citation(build['site']),
        'literature_count': len(literature['papers']),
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
        ads = public_ads(ads_all[th], evidence)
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
