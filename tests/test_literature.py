"""Catalogue coverage must come from citations, not inferred solution claims."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from literature import build_catalogue
from sync_literature import source_papers, dimensions


class LiteratureTests(unittest.TestCase):
    def setUp(self):
        self.paper = dict(arxiv='2101.12345', title='A paper', authors=['Example, A.'],
                          inspire=123, bibtex='@article{Example, title={A paper}}',
                          theories=['IIA'], year=2021, abstract='', sources=['IIA/2101.12345.tex'])
        self.snapshot = dict(schema_version=1, updated='2026-12-27', papers=[self.paper])
        self.refs = {'P': {'arxiv': self.paper['arxiv']}}
        self.ads = {'iia': {'page': {'file': 'iia-ads', 'tab': 'AdS in IIA'}, 'dimensions': [
            {'n': 3, 'id': 'ads3', 'references': ['P'], 'cases': [
                {'references': ['P'], 'solutions': [{'id': 'example', 'name': 'Example solution', 'references': []}]}]}]}}

    def test_collection_deduplicates_by_arxiv_across_theories(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for folder in ('IIA', 'IIB+M-theory'):
                (root / folder).mkdir()
                (root / folder / '2101.12345.tex').touch()
            rows = source_papers(root)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows['2101.12345']['theories'], ['IIA', 'IIB', 'M-theory'])

    def test_broad_citation_does_not_imply_explicit_solution(self):
        p = build_catalogue(self.ads, [], self.refs, self.snapshot)['papers'][0]
        self.assertEqual(p['coverage'], 'cited')
        self.assertEqual(p['solutions'], [])
        self.assertNotIn('sources', p)

    def test_explicit_solution_links_and_unlinked_papers(self):
        self.ads['iia']['dimensions'][0]['cases'][0]['solutions'][0]['references'] = ['P']
        p = build_catalogue(self.ads, [], self.refs, self.snapshot)['papers'][0]
        self.assertEqual(p['coverage'], 'solutions')
        self.assertEqual(p['solutions'][0]['url'], 'iia-ads.html#sol-example')
        p = build_catalogue({}, [], self.refs, self.snapshot)['papers'][0]
        self.assertEqual(p['coverage'], 'unlinked')

    def test_duplicate_metadata_fails_build(self):
        self.snapshot['papers'].append(copy.deepcopy(self.paper))
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            build_catalogue({}, [], self.refs, self.snapshot)

    def test_math_titles_are_searchable_by_dimension(self):
        self.assertEqual(dimensions(r'AdS$_{3}$ and AdS(5)'), [3, 5])

    def test_snapshot_covers_entire_local_collection(self):
        root = Path(__file__).resolve().parents[1]
        source = root / 'Tex_Refs'
        if not source.exists():
            self.skipTest('Local TeX collection is not distributed with the repository')
        snapshot = json.loads((root / 'literature/catalogue.json').read_text())
        self.assertEqual({p['arxiv'] for p in snapshot['papers']}, set(source_papers(source)))
        self.assertTrue(all(1991 <= p['year'] <= 2100 for p in snapshot['papers']))


if __name__ == '__main__':
    unittest.main()
