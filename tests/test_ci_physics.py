"""CI must reuse only intact evidence for exactly matching physics dependencies."""
import copy
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import ci_physics as ci

RUNTIME = {'python': [3, 12], 'system': 'Linux', 'image': 'ubuntu24'}


class PlannerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name)
        for name in ('scripts', 'zoo', 'ads', 'iia', 'iib', 'm11', 'solutions', 'classifications'):
            shutil.copytree(ci.ROOT / name, cls.root / name, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
        for name in ('requirements.txt', 'theories.yaml'):
            shutil.copyfile(ci.ROOT / name, cls.root / name)
        cls.baseline = ci.describe(cls.root, RUNTIME)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def changed(self, relative, append='\n# change\n'):
        p = self.root / relative
        original = p.read_bytes()
        try:
            p.write_bytes(original + append.encode())
            current = ci.describe(self.root, RUNTIME)
        finally:
            p.write_bytes(original)
        old = {j['id']: j['key'] for j in self.baseline['jobs']}
        return {j['id'] for j in current['jobs'] if j['key'] != old[j['id']]}

    def test_site_only_changes_do_not_change_physics_fingerprints(self):
        (self.root / 'site').mkdir(exist_ok=True)
        (self.root / 'site/new.html').write_text('New page')
        (self.root / 'references.yaml').write_text('References changed')
        self.assertEqual(ci.describe(self.root, RUNTIME)['fingerprint'], self.baseline['fingerprint'])

    def test_single_iia_input_changes_only_its_shard(self):
        changed = self.changed('iia/ads/ads4-abjm.json', append='\n')
        self.assertEqual(len(changed), 1)
        self.assertTrue(next(iter(changed)).startswith('iia-'))

    def test_descriptive_global_metadata_does_not_change_physics_fingerprints(self):
        self.assertEqual(self.changed('ads/metadata/m-theory.yaml'), set())
        self.assertEqual(self.changed('scripts/ads_metadata.py'), set())

    def test_iia_checker_does_not_invalidate_other_theories(self):
        self.assertEqual(self.changed('zoo/iia.py'), {'iia-0', 'iia-1'})

    def test_shared_engine_invalidates_all_actual_consumers(self):
        changed = self.changed('zoo/iib.py')
        self.assertEqual(changed, {j['id'] for j in self.baseline['jobs'] if j['group'] != 'five'})

    def test_dependency_change_invalidates_every_shard(self):
        self.assertEqual(len(self.changed('requirements.txt')), len(self.baseline['jobs']))

    def test_new_file_does_not_reshuffle_existing_shards(self):
        path = self.root / 'iia/ads/new-physics.json'
        try:
            path.write_text('{"name":"new"}')
            current = ci.describe(self.root, RUNTIME)
        finally:
            path.unlink()
        old = {j['id']: j['key'] for j in self.baseline['jobs']}
        changed = [j for j in current['jobs'] if old[j['id']] != j['key']]
        self.assertEqual(len(changed), 1)
        self.assertEqual(changed[0]['group'], 'iia')

    def test_new_local_import_becomes_a_dependency(self):
        helper = self.root / 'zoo/new_helper.py'
        checker = self.root / 'zoo/iia.py'
        original = checker.read_bytes()
        try:
            helper.write_text('VALUE = 1\n')
            checker.write_bytes(original + b'\nfrom . import new_helper\n')
            first = ci.describe(self.root, RUNTIME)
            helper.write_text('VALUE = 2\n')
            second = ci.describe(self.root, RUNTIME)
            old = {j['id']: j['key'] for j in first['jobs']}
            self.assertEqual({j['id'] for j in second['jobs'] if old[j['id']] != j['key']}, {'iia-0', 'iia-1'})
        finally:
            checker.write_bytes(original)
            helper.unlink(missing_ok=True)

    def test_fingerprints_are_independent_of_checkout_location(self):
        self.assertEqual(ci.describe(ci.ROOT, RUNTIME)['fingerprint'], self.baseline['fingerprint'])

    def test_all_input_files_appear_once_in_each_group(self):
        for group in ('m11', 'iia', 'iib', 'iib-numeric'):
            jobs = [j for j in self.baseline['jobs'] if j['group'] == group]
            files = [name for j in jobs for name in j['files']]
            self.assertEqual(len(files), len(set(files)))
            self.assertTrue(files)


class CacheTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.cache = Path(self.tmp.name)
        self.job = dict(id='iia-0', group='iia', key='current')
        folder = self.cache / 'iia-0'
        folder.mkdir()
        (folder / 'report.json').write_text('{"Example":{"as_expected":true}}')
        receipt = {'schema': ci.SCHEMA, 'key': 'current', 'success': True,
                   'reports': {'report.json': ci.digest(folder / 'report.json')}}
        self.receipt = folder / 'receipt.json'
        self.receipt.write_text(json.dumps(receipt))

    def test_matching_cache_skips_and_forced_run_does_not(self):
        plan = {'jobs': [self.job]}
        self.assertEqual(ci.pending_jobs(plan, self.cache), [])
        self.assertEqual(ci.pending_jobs(plan, self.cache, force=True), [self.job])

    def test_forced_or_changed_work_invalidates_the_base_success(self):
        self.assertTrue(ci.reusable(self.job, self.cache))
        ci.invalidate_pending([self.job], self.cache)
        self.assertFalse(ci.reusable(self.job, self.cache))
        self.assertEqual(ci.pending_jobs({'jobs': [self.job]}, self.cache), [self.job])

    def test_changed_missing_or_tampered_reports_must_run(self):
        self.assertFalse(ci.reusable(dict(self.job, key='changed'), self.cache))
        report = self.cache / 'iia-0/report.json'
        report.write_text('{}')
        self.assertFalse(ci.reusable(self.job, self.cache))
        report.unlink()
        self.assertFalse(ci.reusable(self.job, self.cache))

    def test_failure_receipt_cannot_be_reused(self):
        receipt = json.loads(self.receipt.read_text())
        receipt['success'] = False
        self.receipt.write_text(json.dumps(receipt))
        self.assertFalse(ci.reusable(self.job, self.cache))

    def test_stale_cache_blocks_site_build(self):
        with self.assertRaisesRegex(ValueError, 'Missing or stale'):
            ci.assemble({'jobs': [dict(self.job, key='new')]}, self.cache, self.cache / 'out')

    def test_failed_execution_leaves_no_success_receipt(self):
        job = dict(self.job, files=['example.json'])
        with patch.object(ci, 'execute', side_effect=RuntimeError('checker failed')):
            with self.assertRaisesRegex(RuntimeError, 'checker failed'):
                ci.run(job, self.cache)
        self.assertFalse(self.receipt.exists())

    def test_workflow_checks_cannot_be_bypassed_by_a_failed_worker(self):
        import yaml
        # BaseLoader preserves YAML's 'on' key as a string.
        workflow = yaml.load((ci.ROOT / '.github/workflows/ci.yml').read_text(), Loader=yaml.BaseLoader)
        jobs = workflow['jobs']
        self.assertEqual(jobs['build']['needs'], ['plan', 'checks'])
        steps = jobs['build']['steps']
        gate = next(s for s in steps if s.get('name') == 'Require successful physics checks')
        self.assertIn('success|skipped)', gate['run'])
        self.assertIn('exit 1', gate['run'])
        names = [s.get('name') for s in steps]
        self.assertLess(names.index('Require successful physics checks'), names.index('Build from matching verification reports'))
        self.assertIn('schedule', workflow['on'])
        self.assertIn('full_verification', workflow['on']['workflow_dispatch']['inputs'])


if __name__ == '__main__':
    unittest.main()
