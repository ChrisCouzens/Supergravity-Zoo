"""Build the static site into _site/ from the data files.

    python scripts/build.py [--results results/verification.json] [--repo URL]
"""
import argparse, datetime, json, os, subprocess
from common import ROOT, load_yaml, load_records, load_classifications, load_ads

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
    try:
        commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    except OSError:
        commit = ''
    data = {
        'solutions': list(recs.values()),
        'references': load_yaml(ROOT / 'references.yaml'),
        'theories': load_yaml(ROOT / 'theories.yaml'),
        'classifications': load_classifications(),
        'results': {k: v for k, v in results.items() if k in recs or k.startswith('check:')},
        'build': {'date': datetime.date.today().isoformat(), 'commit': commit or os.environ.get('GITHUB_SHA', ''), 'repo': a.repo},
    }
    # Keep the solution order stable and meaningful: by theory, then the order in ORDER if present.
    order = (ROOT / 'solutions' / 'ORDER').read_text().split() if (ROOT / 'solutions' / 'ORDER').exists() else []
    data['solutions'].sort(key=lambda r: (order.index(r['id']) if r['id'] in order else len(order), r['id']))
    blob = json.dumps(data, ensure_ascii=False).replace('</', '<\\/')
    # Page tabs: the 5d page, then one tab per ads/<theory>.yaml (M-theory, IIB, IIA first).
    ads_all = load_ads()
    pref = ['m-theory', 'iib', 'iia']
    ads_order = sorted(ads_all, key=lambda t: (pref.index(t) if t in pref else len(pref), t))
    pages = [('index.html', '5d minimal')] + [(ads_all[t]['page']['file'] + '.html', ads_all[t]['page']['tab']) for t in ads_order]
    def tabs(current):
        links = ''.join(f'<a href="{f}"' + (' aria-current="page"' if f == current else '') + f'>{l}</a>' for f, l in pages)
        return f'<div class="ptabs" role="navigation" aria-label="Sections of the zoo">{links}</div>'
    html = (ROOT / 'site' / 'template.html').read_text(encoding='utf-8').replace('__TABS__', tabs('index.html')).replace('__DATA__', blob)
    out = __import__('pathlib').Path(a.out)
    (out / 'api').mkdir(parents=True, exist_ok=True)
    (out / 'index.html').write_text(html, encoding='utf-8')
    (out / 'api' / 'solutions.json').write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding='utf-8')
    (out / '.nojekyll').write_text('')
    print(f'Built {out / "index.html"} with {len(recs)} solutions, {len(data["results"])} verification results.')
    # AdS-by-dimension pages, one per ads/<theory>.yaml.
    theories = data['theories']
    # Supersymmetry conditions transcribed from the classification papers: ads/conditions/<theory>/*.json.
    code = {'m-theory': '11d'}
    conds = {}
    cdir = ROOT / 'ads' / 'conditions'
    for f in sorted(cdir.glob('*/*.json')) if cdir.exists() else []:
        c = json.loads(f.read_text(encoding='utf-8'))
        c['file'] = f'conditions/{f.parent.name}/{f.name}'
        conds.setdefault(f.parent.name, []).append(c)
        (out / 'conditions' / f.parent.name).mkdir(parents=True, exist_ok=True)
        (out / 'conditions' / f.parent.name / f.name).write_text(f.read_text(encoding='utf-8'), encoding='utf-8')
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
        ads = ads_all[th]
        page = {
            'ads': ads,
            'theory': theories.get(ads.get('theory', th), {}),
            'references': data['references'],
            'solutions': [r for r in recs.values() if r.get('theory') == ads.get('theory', th)],
            'build': data['build'],
            'conditions': conditions_for(th),
        }
        blob = json.dumps(page, ensure_ascii=False).replace('</', '<\\/')
        name = ads['page']['file']
        html = (ROOT / 'site' / 'ads.html').read_text(encoding='utf-8').replace('__TABS__', tabs(name + '.html')).replace('__TITLE__', ads['page']['title']).replace('__DATA__', blob)
        (out / f'{name}.html').write_text(html, encoding='utf-8')
        (out / 'api' / f'{name}.json').write_text(json.dumps(page, ensure_ascii=False, indent=1), encoding='utf-8')
        print(f'Built {out / (name + ".html")}: {len(ads.get("dimensions", []))} AdS dimensions, {len(page["conditions"])} condition files.')

if __name__ == '__main__':
    main()
