"""Regression checks for scientific verification claims in pages and exports."""
import json
import pathlib
import sys
import tempfile
import unittest
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'scripts'))
from ads_verification import Evidence, fingerprint


class VerificationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = pathlib.Path(self.tmp.name)
        self.source = self.root / 'solution.json'
        self.source.write_text(json.dumps({'name': 'Example', 'orientation': -1}))
        self.checker = self.root / 'checker.py'
        self.checker.write_text('# checker\n')
        self.report = self.root / 'result.json'
        self.row = dict(file='solution.json', source_sha256=fingerprint(self.source),
                        checker_file='checker.py', checker_sha256=fingerprint(self.checker),
                        expect='pass', as_expected=True, passes_with_sigma=[-1],
                        residuals={'-1': {'Einstein': 1e-45}}, tolerance=1e-30, nparam=2, npts=2)

    def evaluate(self, row=None):
        self.report.write_text(json.dumps({'Example': self.row if row is None else row}))
        return Evidence([self.report], self.root).field_equations('solution.json')['status']

    def test_requires_actual_evidence(self):
        self.assertEqual(Evidence([], self.root).field_equations('solution.json')['status'], 'not_run')
        self.assertEqual(self.evaluate(), 'pass')

    def test_stale_source_and_checker_do_not_pass(self):
        self.source.write_text(self.source.read_text() + '\n')
        self.assertEqual(self.evaluate(), 'unconfirmed')
        self.row['source_sha256'] = fingerprint(self.source)
        self.checker.write_text('# changed\n')
        self.assertEqual(self.evaluate(), 'unconfirmed')

    def test_negative_control_is_not_verified(self):
        self.row.update(expect='fail', as_expected=True, passes_with_sigma=[])
        self.assertEqual(self.evaluate(), 'fail')

    def test_wrong_orientation_and_large_residual_fail(self):
        self.row['passes_with_sigma'] = [1]
        self.assertEqual(self.evaluate(), 'fail')
        self.row['passes_with_sigma'] = [-1]
        self.row['residuals']['-1']['Einstein'] = 0.1
        self.assertEqual(self.evaluate(), 'fail')

    def test_all_cases_in_a_file_are_required(self):
        self.source.write_text(json.dumps([{'name': 'Example'}, {'name': 'Missing'}]))
        self.row['source_sha256'] = fingerprint(self.source)
        self.assertEqual(self.evaluate(), 'not_run')

    def test_historical_prose_and_untracked_reports_do_not_pass(self):
        del self.row['source_sha256']
        self.assertEqual(self.evaluate(), 'unconfirmed')
        result = Evidence([], self.root).solution(dict(id='sample', check='solution.json',
                                                     supercharges=8, susy_counted='8'))
        self.assertEqual(result['supersymmetry']['status'], 'not_run')

    def test_newer_failure_cannot_fall_back_to_old_success(self):
        self.row['recorded_at'] = '2026-01-01T00:00:00Z'
        self.report.write_text(json.dumps({'Example': self.row}))
        newer = self.root / 'newer.json'
        row = dict(self.row, recorded_at='2026-02-01T00:00:00Z', as_expected=False)
        newer.write_text(json.dumps({'Example': row}))
        evidence = Evidence([newer, self.report], self.root)
        self.assertEqual(evidence.field_equations('solution.json')['status'], 'fail')

    def test_pages_and_downloads_share_results(self):
        from build import public_ads
        from export import solution_ads
        self.report.write_text(json.dumps({'Example': self.row}))
        evidence = Evidence([self.report], self.root)
        solution = dict(id='sample', name='Sample', check=str(self.source), supercharges=8,
                        fields=[], susy_counted='8', checked='pass')
        dim = dict(n=3, cases=[dict(name='Example class', form_checked=True, solutions=[solution])])
        page = public_ads(dict(dimensions=[dim]), evidence)['dimensions'][0]['cases'][0]
        download = solution_ads(solution, dim, dict(name='Example class'), '11d', {}, {}, evidence)
        self.assertEqual(page['solutions'][0]['verification'], download['verification'])
        self.assertTrue(page['solutions'][0]['verified'])
        self.assertTrue(download['verified']['field_equations'])
        self.assertFalse(page['solutions'][0]['susy_verified'])
        self.assertFalse(download['verified']['supersymmetry'])
        self.assertFalse(page['form_checked'])

    def test_spinor_evidence_is_a_bound_not_a_verification(self):
        row = dict(self.row, method='curvature_kernel', kernel=8)
        self.report.write_text(json.dumps({'sample': row}))
        result = Evidence([self.report], self.root).solution(dict(id='sample', check='solution.json', supercharges=8))
        spinor = result['supersymmetry']
        self.assertEqual(spinor['status'], 'recorded')
        self.assertEqual(spinor['local_upper_bound'], 8)
        self.assertTrue(spinor['matches_listed'])


if __name__ == '__main__':
    unittest.main()
