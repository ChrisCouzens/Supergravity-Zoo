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
    html = (ROOT / 'site' / 'template.html').read_text(encoding='utf-8').replace('__DATA__', blob)
    out = __import__('pathlib').Path(a.out)
    (out / 'api').mkdir(parents=True, exist_ok=True)
    (out / 'index.html').write_text(html, encoding='utf-8')
    (out / 'api' / 'solutions.json').write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding='utf-8')
    (out / '.nojekyll').write_text('')
    print(f'Built {out / "index.html"} with {len(recs)} solutions, {len(data["results"])} verification results.')
    # AdS-by-dimension pages (one per theory with an ads/<theory>.yaml; currently M-theory).
    theories = data['theories']
    for th, ads in load_ads().items():
        page = {
            'ads': ads,
            'theory': theories.get(ads.get('theory', th), {}),
            'references': data['references'],
            'solutions': [r for r in recs.values() if r.get('theory') == ads.get('theory', th)],
            'build': data['build'],
        }
        blob = json.dumps(page, ensure_ascii=False).replace('</', '<\\/')
        name = {'m-theory': 'm-theory-ads'}.get(th, th + '-ads')
        html = (ROOT / 'site' / 'ads.html').read_text(encoding='utf-8').replace('__DATA__', blob)
        (out / f'{name}.html').write_text(html, encoding='utf-8')
        (out / 'api' / f'{name}.json').write_text(json.dumps(page, ensure_ascii=False, indent=1), encoding='utf-8')
        print(f'Built {out / (name + ".html")}: {len(ads.get("dimensions", []))} AdS dimensions.')

if __name__ == '__main__':
    main()
