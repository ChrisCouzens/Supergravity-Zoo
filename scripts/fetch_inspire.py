"""Add the INSPIRE record number, texkey and BibTeX of every reference that lacks them.

    python scripts/fetch_inspire.py

Reads references.yaml and looks each new entry up by arXiv number, or by journal, volume and page for older papers.
Writes the fields inspire and texkey into references.yaml and the BibTeX record into references.bib. Needs the network.
"""
import json, re, sys, time, urllib.parse, urllib.request
from common import ROOT, load_yaml

API = 'https://inspirehep.net/api/literature'
YAML, BIB = ROOT / 'references.yaml', ROOT / 'references.bib'

def get(url):
    time.sleep(0.4)                          # INSPIRE allows 15 requests per 5 seconds
    with urllib.request.urlopen(url, timeout=30) as r:
        return r.read().decode('utf-8')

def lookup(r):
    q = f"arxiv:{r['arxiv']}" if r.get('arxiv') else 'j "{},{},{}"'.format(r['journal'].replace(' ', ''), r['volume'], r['page'])
    hits = json.loads(get(f'{API}?size=2&fields=control_number,texkeys&q=' + urllib.parse.quote(q)))['hits']['hits']
    if len(hits) != 1:
        raise LookupError(f'{len(hits)} INSPIRE records for {q}')
    m = hits[0]['metadata']
    return m['control_number'], m['texkeys'][0]

def main():
    refs, text, bib, failed = load_yaml(YAML), YAML.read_text(encoding='utf-8'), BIB.read_text(encoding='utf-8'), 0
    for key, r in refs.items():
        if r.get('inspire') and '{' + str(r.get('texkey')) + ',' in bib:
            continue
        try:
            rec, texkey = lookup(r)
            entry = get(f'{API}/{rec}?format=bibtex').strip()
        except (LookupError, KeyError, OSError) as e:
            print(f'{key}: {e}'); failed += 1
            continue
        block = re.search(rf'^{re.escape(key)}:\n(?:[ #].*\n|\n(?=[ ]))*', text, re.M).group(0)
        body = re.sub(r'^  (inspire|texkey):.*\n', '', block, flags=re.M).rstrip('\n')
        text = text.replace(block, f'{body}\n  inspire: {rec}\n  texkey: "{texkey}"\n', 1)
        if '{' + texkey + ',' not in bib:
            bib = bib.rstrip('\n') + '\n\n' + entry + '\n'
        print(f'{key}: {texkey}')
    YAML.write_text(text, encoding='utf-8'); BIB.write_text(bib, encoding='utf-8')
    sys.exit(1 if failed else 0)

if __name__ == '__main__':
    main()
