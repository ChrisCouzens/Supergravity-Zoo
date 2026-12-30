"""Publish the committed INSPIRE snapshot and link papers to catalogue entries."""
import copy
import json
import re
from common import ROOT


def referenced_keys(value, refs):
    found = set()
    def walk(item):
        if isinstance(item, dict):
            for key, child in item.items():
                # Verification prose is internal; it must not imply scientific coverage.
                if key not in ('status', 'checked', 'susy_counted'):
                    walk(child)
        elif isinstance(item, list):
            for child in item:
                walk(child)
        elif isinstance(item, str):
            if item in refs:
                found.add(item)
            for match in re.finditer(r'\[([^\[\]]+)\]', item):
                found.update(key for key in re.split(r'[,;] ?', match.group(1)) if key in refs)
    walk(value)
    return found


def build_catalogue(ads_all, recs, refs, snapshot=None):
    path = ROOT / 'literature' / 'catalogue.json'
    snapshot = json.loads(path.read_text(encoding='utf-8')) if snapshot is None else snapshot
    if snapshot.get('schema_version') != 1:
        raise ValueError('Unsupported literature snapshot version')
    papers = copy.deepcopy(snapshot['papers'])
    by_arxiv = {}
    for p in papers:
        if p['arxiv'] in by_arxiv:
            raise ValueError('Duplicate literature record: ' + p['arxiv'])
        if not all(p.get(k) for k in ('title', 'authors', 'inspire', 'bibtex', 'theories')):
            raise ValueError('Incomplete literature record: ' + p['arxiv'])
        p['solutions'], p['catalogue_links'] = [], []
        # Local source paths are collection bookkeeping, not public download links.
        p.pop('sources', None)
        p.pop('texkey', None)
        by_arxiv[p['arxiv']] = p

    def attach(keys, field, link):
        for key in keys:
            arxiv = refs.get(key, {}).get('arxiv')
            p = by_arxiv.get(arxiv)
            if p and link not in p[field]:
                p[field].append(link)

    for r in recs:
        attach(referenced_keys(r.get('references', []), refs), 'solutions',
               {'name': r['name'], 'url': '5d-minimal.html#sol-' + r['id']})
    for ads in ads_all.values():
        file = ads['page']['file'] + '.html'
        for d in ads['dimensions']:
            link = {'name': ads['page']['tab'] + ', ' + str(d['n']), 'url': file + '#' + d['id']}
            attach(referenced_keys(d, refs), 'catalogue_links', link)
            for case in d.get('cases', []):
                for solution in case.get('solutions', []):
                    attach(referenced_keys([solution.get('references', []), solution.get('global_properties')], refs), 'solutions',
                           {'name': solution['name'], 'url': file + '#sol-' + solution['id']})
    for p in papers:
        p['coverage'] = 'solutions' if p['solutions'] else 'cited' if p['catalogue_links'] else 'unlinked'
        p['arxiv_url'] = 'https://arxiv.org/abs/' + p['arxiv']
        p['inspire_url'] = 'https://inspirehep.net/literature/' + str(p['inspire'])
    return {'schema_version': 1, 'updated': snapshot['updated'], 'metadata_source': 'INSPIRE-HEP',
            'papers': sorted(papers, key=lambda p: (p['year'], p['arxiv']), reverse=True)}

