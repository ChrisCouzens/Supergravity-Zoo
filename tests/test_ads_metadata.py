"""Global claims need scoped evidence and must not change local physics claims."""
import copy
from pathlib import Path
import sys
import tempfile
import unittest
import yaml
import jsonschema
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from ads_metadata import enrich_ads
from ads_verification import Evidence
from common import ROOT, load_ads, load_yaml
from build import public_ads
from export import solution_ads
from literature import build_catalogue


class MetadataTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = load_ads()
        cls.refs = load_yaml(ROOT / 'references.yaml')
        cls.meta = load_yaml(ROOT / 'ads/metadata/m-theory.yaml')
        cls.ads = enrich_ads(cls.raw, cls.refs)

    def mutate(self, change, dimension='ads5'):
        meta = copy.deepcopy(self.meta)
        change(meta['dimensions'][dimension])
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / 'm-theory.yaml').write_text(yaml.safe_dump(meta))
            return enrich_ads(self.raw, self.refs, tmp)

    def test_all_target_cases_and_solutions_have_scoped_metadata(self):
        expected = {'ads-high': 0, 'ads7': 2, 'ads6': 0, 'ads5': 13,
                    'ads4': 13, 'ads3': 13, 'ads2': 14}
        self.assertEqual(set(self.meta['dimensions']), set(expected))
        for d in self.ads['m-theory']['dimensions']:
            self.assertIn('assumptions', d['classification'])
            solutions = [s for c in d['cases'] for s in c.get('solutions', [])]
            self.assertEqual(len(solutions), expected[d['id']])
            for c in d['cases']:
                self.assertTrue(c['classification']['evidence'])
            for s in solutions:
                g = s['global_properties']
                self.assertEqual(g['record_scope'], 'local_representative')
                self.assertEqual(g['flux_quantisation']['status'], 'not_imposed')
                self.assertTrue(g['boundary_conditions'])
                self.assertTrue(g['parameter_restrictions'])
                self.assertTrue(g['evidence'])

    def test_scientific_inputs_and_individual_counts_are_unchanged(self):
        original = copy.deepcopy(self.raw)
        enriched = enrich_ads(self.raw, self.refs)
        self.assertEqual(self.raw, original)
        for theory, ads in enriched.items():
            for before, after in zip(self.raw[theory]['dimensions'], ads['dimensions']):
                for c1, c2 in zip(before['cases'], after['cases']):
                    for x1, x2 in zip(c1.get('solutions', []), c2.get('solutions', [])):
                        self.assertEqual(x1, {k: v for k, v in x2.items() if k != 'global_properties'})
                    self.assertEqual(c1['susy'], c2['susy'])

    def test_rejects_unknown_reference_case_and_solution(self):
        with self.assertRaisesRegex(ValueError, 'unknown reference'):
            self.mutate(lambda d: d['classification']['evidence'][0].update(reference='UNKNOWN'))
        with self.assertRaisesRegex(ValueError, 'unknown reference'):
            self.mutate(lambda d: d['classification']['limitations'].append('See [Unknown99].'))
        with self.assertRaisesRegex(ValueError, 'exactly one case'):
            self.mutate(lambda d: d['cases'][0].update(match_reference='UNKNOWN'))
        with self.assertRaisesRegex(ValueError, 'coverage mismatch'):
            self.mutate(lambda d: d['solutions'].update(unknown=next(iter(d['solutions'].values()))))

    def test_requires_complete_coverage_and_unique_case_matches(self):
        with self.assertRaisesRegex(ValueError, 'coverage mismatch'):
            self.mutate(lambda d: d['solutions'].pop('llm-axisymmetric-example'))
        with self.assertRaisesRegex(ValueError, 'every case'):
            self.mutate(lambda d: d['cases'].pop())
        with self.assertRaisesRegex(ValueError, 'duplicate metadata'):
            self.mutate(lambda d: d['cases'].append(copy.deepcopy(d['cases'][0])))

    def test_schema_rejects_unknown_status_or_verification_fields(self):
        with self.assertRaises(jsonschema.ValidationError):
            self.mutate(lambda d: d['solutions']['llm-axisymmetric-example']['regularity'].update(status='verified'))
        with self.assertRaises(jsonschema.ValidationError):
            self.mutate(lambda d: d['solutions']['llm-axisymmetric-example'].update(verified=True))
        with self.assertRaises(jsonschema.ValidationError):
            self.mutate(lambda d: d['classification'].update(assumptions=[]))

    def test_no_go_results_keep_global_hypotheses(self):
        for d in self.ads['m-theory']['dimensions']:
            if not d.get('non_existence'):
                continue
            theorem = d['non_existence'][0]
            hypotheses = ' '.join(theorem['assumptions']).lower()
            for word in ('smooth', 'compact', 'boundary'):
                self.assertIn(word, hypotheses)
            self.assertTrue(theorem['limitations'])
        case = self.meta['dimensions']['ads3']['cases'][2]
        self.assertEqual(case['classification']['kind'], 'explicit_families')
        self.assertIn('different supersymmetries', case['classification']['statement'])

    def test_local_examples_and_orbifolds_do_not_claim_smooth_completions(self):
        d5 = self.meta['dimensions']['ads5']['solutions']
        self.assertEqual(d5['llm-axisymmetric-example']['completion']['status'], 'local_only')
        self.assertEqual(d5['llm-axisymmetric-example']['regularity']['status'], 'not_recorded')
        self.assertEqual(d5['ads5-m5-spindle']['regularity']['status'], 'orbifold')
        self.assertEqual(d5['ads5-m5-disc']['source_content']['status'], 'smeared')
        d3 = self.meta['dimensions']['ads3']['solutions']
        self.assertIn('subtle', d3['ads3-m5-spindle-spindle']['flux_quantisation']['description'])

    def test_empty_excluded_sectors_require_scoped_no_go_evidence(self):
        for dim_id in ('ads-high', 'ads6'):
            d = self.meta['dimensions'][dim_id]
            self.assertEqual(d['solutions'], {})
            self.assertEqual(d['classification']['kind'], 'non_existence')
            self.assertTrue(d['non_existence'][0]['evidence'])
            with self.assertRaises(jsonschema.ValidationError):
                self.mutate(lambda d: d.pop('non_existence'), dim_id)
            with self.assertRaises(jsonschema.ValidationError):
                self.mutate(lambda d: d['classification'].update(kind='local_classification'), dim_id)
        with self.assertRaises(jsonschema.ValidationError):
            self.mutate(lambda d: d.update(cases=[], solutions={}))
        with self.assertRaises(jsonschema.ValidationError):
            self.mutate(lambda d: d['solutions'].update(fake=next(iter(
                self.meta['dimensions']['ads7']['solutions'].values()))), 'ads6')

    def test_non_existence_scope_must_agree_with_catalogue_status(self):
        raw = copy.deepcopy(self.raw)
        next(d for d in raw['m-theory']['dimensions'] if d['id'] == 'ads6')['status'] = 'partial'
        with self.assertRaisesRegex(ValueError, 'must match the dimension status'):
            enrich_ads(raw, self.refs)

    def test_quotient_and_endpoint_distinctions_remain_explicit(self):
        seven = self.meta['dimensions']['ads7']['solutions']
        four = self.meta['dimensions']['ads4']['solutions']
        two = self.meta['dimensions']['ads2']['solutions']
        self.assertEqual(seven['ads7xs4-zk']['regularity']['status'], 'orbifold')
        self.assertEqual(four['abjm']['regularity']['status'], 'smooth')
        for sid in ('lukas-saffin-cy', 'lukas-saffin-nk'):
            self.assertEqual(four[sid]['completion']['status'], 'local_only')
            self.assertEqual(four[sid]['regularity']['status'], 'singular')
        self.assertEqual(two['ads2-m2-multicharge-spindle']['source_content']['status'], 'branch_dependent')
        self.assertEqual(two['ads2-m2-disc']['source_content']['status'], 'smeared')
        self.assertEqual(two['ads2-m2-disc']['regularity']['status'], 'singular')
        self.assertEqual(two['ads2-m5-spindle-h3']['regularity']['status'], 'orbifold')

    def test_high_supersymmetry_and_horizon_theorems_keep_their_scope(self):
        four = self.meta['dimensions']['ads4']['cases'][0]['classification']
        hypotheses = ' '.join(four['assumptions']).lower()
        for word in ('16', 'compact', 'boundary', 'either', 'or an isometry algebra'):
            self.assertIn(word, hypotheses)
        two = self.meta['dimensions']['ads2']
        self.assertEqual(two['cases'][0]['classification']['kind'], 'explicit_families')
        limits = ' '.join(two['classification']['limitations'])
        self.assertIn('rotating', limits)
        self.assertIn('compact-horizon', limits)
        high = self.meta['dimensions']['ads-high']['classification']
        self.assertIn('catalogue derivation', high['evidence'][0]['location'])
        self.assertEqual(high['evidence'][0]['reference'], 'CJS78')

    def test_page_and_download_metadata_agree_without_granting_verification(self):
        evidence = Evidence([])
        ads = self.ads['m-theory']
        page = public_ads(ads, evidence)
        for dim, pd in zip(ads['dimensions'], page['dimensions']):
            for case, pc in zip(dim['cases'], pd['cases']):
                for sol, ps in zip(case.get('solutions', []), pc.get('solutions', [])):
                    download = solution_ads(sol, dim, case, '11d', self.refs, {}, evidence)
                    self.assertEqual(download['global_properties'], ps['global_properties'])
                    self.assertEqual(download['classification_scope']['dimension'], pd['classification'])
                    self.assertEqual(download['classification_scope']['case'], pc['classification'])
                    self.assertEqual(download['verification'], ps['verification'])
                    self.assertFalse(download['verified']['field_equations'])
                    cited = {r['key'] for r in download['references']}
                    self.assertTrue({e['reference'] for e in sol['global_properties']['evidence']} <= cited)

    def test_global_evidence_links_to_literature_solution(self):
        papers = build_catalogue(self.ads, [], self.refs)['papers']
        spindle = next(p for p in papers if p['arxiv'] == '2404.08083')
        self.assertTrue(any(s['url'].endswith('#sol-ads5-m5-spindle') for s in spindle['solutions']))

    def test_prose_has_no_hidden_control_characters_or_double_math_escapes(self):
        def walk(value):
            if isinstance(value, dict):
                for v in value.values(): walk(v)
            elif isinstance(value, list):
                for v in value: walk(v)
            elif isinstance(value, str):
                self.assertFalse(any(ord(c) < 32 for c in value), repr(value))
                self.assertNotIn('\\\\', value)
        walk(self.meta)


if __name__ == '__main__':
    unittest.main()
