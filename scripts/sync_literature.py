"""Refresh the offline literature snapshot from Tex_Refs and INSPIRE.

python scripts/sync_literature.py [--offline] [--import-cache DIRECTORY ...]

Builds never contact INSPIRE. Tex_Refs and the metadata cache may stay local;
commit literature/catalogue.json so CI can publish the same catalogue.
"""
import argparse
import datetime
import html
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path
from common import ROOT, load_yaml

API = 'https://inspirehep.net/api/arxiv/'
ID = re.compile(r'(?:\d{4}\.\d{4,5}|hep-th/\d{7})\Z')


def plain(text):
    text = html.unescape(re.sub(r'<[^>]+>', '', text or ''))
    text = re.sub(r'\\(?:mathcal|mathrm|mathbb|text|textrm|mathbf|mathfrak)\s*', '', text)
    for old, new in [(r'\times', ' × '), (r'\Sigma', 'Σ'), (r'\gamma', 'γ'),
                     (r'\oplus', ' ⊕ '), (r'\ltimes', ' ⋉ '), (r'\prime', '′'),
                     (r'\leq', ' ≤ '), (r'\geq', ' ≥ ')]:
        text = text.replace(old, new)
    text = re.sub(r'\\[,;! ]', ' ', text)
    text = re.sub(r'\\[A-Za-z]+', '', text)
    text = re.sub(r'\)(?=AdS)', ') ', text)
    return re.sub(r'\s+', ' ', re.sub(r'[$_{}^]', '', text)).strip()


def dimensions(*texts):
    text = ' '.join(plain(t) for t in texts)
    return sorted({int(n) for n in re.findall(r'\bAdS\s*\(?\s*([2-7])\b', text, re.I)})


def theory_names(folder):
    return [name for token, name in [('IIA', 'IIA'), ('IIB', 'IIB'), ('M-theory', 'M-theory')]
            if token in folder.split('+')]


def source_papers(source):
    found = {}
    for p in sorted(source.rglob('*.tex')):
        arxiv = p.stem.replace('hep-th_', 'hep-th/')
        if not ID.fullmatch(arxiv):
            continue
        row = found.setdefault(arxiv, {'sources': [], 'theories': []})
        row['sources'].append(p.relative_to(source).as_posix())
        row['theories'] = sorted(set(row['theories']) | set(theory_names(p.parent.name)))
        if not row['theories']:
            raise ValueError(f'Unrecognised theory folder: {p}')
    return found


def import_records(paths):
    records = {}
    def visit(value):
        if isinstance(value, dict):
            meta = value.get('metadata')
            if isinstance(meta, dict) and meta.get('titles'):
                for a in meta.get('arxiv_eprints', []):
                    records[a['value']] = value
            else:
                for v in value.values():
                    visit(v)
        elif isinstance(value, list):
            for v in value:
                visit(v)
    for directory in paths:
        for p in sorted(Path(directory).rglob('*.json')):
            try:
                visit(json.loads(p.read_text(encoding='utf-8')))
            except (ValueError, OSError, UnicodeError):
                continue
    return records


def notes(index):
    out = {}
    if index.exists():
        for line in index.read_text(encoding='utf-8').splitlines():
            if line.startswith('- ') and ' — ' in line:
                ids, text = line[2:].split(' — ', 1)
                for a in ids.split(', '):
                    out[a.replace('hep-th_', 'hep-th/')] = text
    return out


def get(url):
    with urllib.request.urlopen(url, timeout=40) as response:
        return response.read().decode('utf-8')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--offline', action='store_true')
    ap.add_argument('--refresh', action='store_true', help='refetch INSPIRE metadata for every paper')
    ap.add_argument('--source', type=Path, default=ROOT / 'Tex_Refs')
    ap.add_argument('--cache', type=Path, default=ROOT / 'work' / 'literature-cache')
    ap.add_argument('--import-cache', action='append', default=[], type=Path)
    ap.add_argument('--out', type=Path, default=ROOT / 'literature' / 'catalogue.json')
    a = ap.parse_args()
    if a.offline and a.refresh:
        ap.error('--refresh cannot be combined with --offline')
    sources = source_papers(a.source)
    if not sources:
        raise SystemExit('No numbered TeX sources found; snapshot was not changed.')
    imported = import_records(a.import_cache + ([a.cache] if a.cache.exists() else []))
    old = json.loads(a.out.read_text()) if a.out.exists() else {}
    old = {x['arxiv']: x for x in old.get('papers', [])}
    refs = {r['arxiv']: r for r in load_yaml(ROOT / 'references.yaml').values() if r.get('arxiv')}
    bibs = {match.group(1): entry.strip() for entry in re.split(r'\n(?=@)', (ROOT / 'references.bib').read_text())
            if (match := re.match(r'@\w+\{([^,]+),', entry))}
    imported_bib = {}
    for directory in a.import_cache + [a.cache]:
        if not directory.exists():
            continue
        for path in sorted(directory.rglob('*.bib')):
            text = path.read_text(encoding='utf-8')
            eprint = re.search(r'eprint\s*=\s*[\"{]([^\"}]+)', text)
            imported_bib[eprint.group(1) if eprint else path.stem.replace('hep-th_', 'hep-th/')] = text
    collection_notes = notes(a.source / 'INDEX.md')
    papers, errors = [], []
    a.cache.mkdir(parents=True, exist_ok=True)
    for arxiv, source in sorted(sources.items()):
        try:
            ref = refs.get(arxiv, {})
            record = imported.get(arxiv)
            previous = old.get(arxiv, {})
            if not a.offline and (a.refresh or record is None and not previous.get('abstract')):
                time.sleep(0.4)
                record = json.loads(get(API + arxiv))
                (a.cache / (arxiv.replace('/', '_') + '.json')).write_text(json.dumps(record))
            if record:
                meta = record['metadata']
                inspire = meta.get('control_number') or ref.get('inspire') or previous.get('inspire')
                if not inspire and str(record.get('id', '')).isdigit():
                    inspire = int(record['id'])
                abstract = next((x['value'] for x in meta.get('abstracts', []) if x.get('source') == 'arXiv'),
                                next((x['value'] for x in meta.get('abstracts', [])), ''))
                row = {'title': plain(meta['titles'][0]['title']),
                       'authors': [x['full_name'] for x in meta.get('authors', [])],
                       'abstract': plain(abstract), 'inspire': inspire,
                       'texkey': next(iter(meta.get('texkeys', [])), ref.get('texkey', ''))}
            elif ref:
                row = {key: ref.get(key) for key in ('title', 'authors', 'inspire', 'texkey')}
                row['title'] = plain(row['title'])
                row['abstract'] = previous.get('abstract', '')
            elif previous:
                row = {k: previous.get(k) for k in ('title', 'authors', 'abstract', 'inspire', 'texkey')}
            else:
                raise ValueError('No INSPIRE metadata available offline')
            # references.bib can hold abridged entries, so it is the last resort; --refresh always asks INSPIRE.
            bib = None if a.refresh else (imported_bib.get(arxiv) or previous.get('bibtex')
                                          or bibs.get(row.get('texkey')) or bibs.get(ref.get('texkey')))
            if not bib and not a.offline:
                time.sleep(0.4)
                bib = get(API + arxiv + '?format=bibtex').strip()
                (a.cache / (arxiv.replace('/', '_') + '.bib')).write_text(bib)
            if not bib or not bib.lstrip().startswith('@') or not row.get('title') or not row.get('inspire'):
                raise ValueError('Missing INSPIRE title, record number or BibTeX')
            row['texkey'] = re.match(r'@\w+\{([^,]+),', bib.lstrip()).group(1)
            row.update(arxiv=arxiv, year=(1900 if int(arxiv[-7:-5]) >= 91 else 2000) + int(arxiv[-7:-5]) if arxiv.startswith('hep-th/') else 2000 + int(arxiv[:2]),
                       bibtex=bib.strip(), **source, collection_note=collection_notes.get(arxiv, ''))
            row['dimensions_mentioned'] = dimensions(row['title'], row['abstract'], row['collection_note'])
            papers.append(row)
        except (ValueError, KeyError, OSError) as exc:
            errors.append(f'{arxiv}: {exc}')
    if errors:
        raise SystemExit('Snapshot was not changed:\n' + '\n'.join(errors))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    snapshot = {'schema_version': 1, 'updated': datetime.date.today().isoformat(),
                'metadata_source': 'INSPIRE-HEP', 'papers': papers}
    a.out.write_text(json.dumps(snapshot, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'Wrote {len(papers)} papers from {sum(len(x["sources"]) for x in papers)} TeX files to {a.out}')


if __name__ == '__main__':
    main()
