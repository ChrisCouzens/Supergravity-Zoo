"""Evidence used by both the AdS pages and their downloadable records.

Only results tied to the current input and checker can award a numerical-check badge.
An expected failure (negative control) is never a verified solution.
"""
import datetime
import hashlib
import json
import math
from pathlib import Path

from common import ROOT


def fingerprint(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def provenance(path, checker):
    path = Path(path).resolve()
    relative = path.relative_to(ROOT) if path.is_relative_to(ROOT) else path
    return {'file': str(relative), 'source_sha256': fingerprint(path),
            'checker_file': checker, 'checker_sha256': fingerprint(ROOT / checker),
            'recorded_at': datetime.datetime.now(datetime.timezone.utc).isoformat()}


def specs(path):
    data = json.loads(Path(path).read_text(encoding='utf-8'))
    return data if isinstance(data, list) else data.get('solutions', [data])


class Evidence:
    def __init__(self, paths=(), root=ROOT):
        self.root = Path(root)
        self.records = {}
        self.spinors = {}
        for path in sorted(map(Path, paths)):
            data = json.loads(path.read_text(encoding='utf-8'))
            if not isinstance(data, dict):
                continue
            for name, result in data.items():
                if not isinstance(result, dict) or not result.get('file'):
                    continue
                file = self.path(result['file'])
                key = (file, name)
                target = self.spinors if result.get('method') == 'curvature_kernel' else self.records
                rank = (result.get('recorded_at') or '', path.stat().st_mtime_ns, str(path))
                old = target.get(key)
                if old is None or rank > old[0]:
                    target[key] = (rank, result)

    def path(self, path):
        path = Path(path)
        return (path if path.is_absolute() else self.root / path).resolve()

    def current(self, row, path):
        checker = row.get('checker_file')
        return (row.get('source_sha256') == fingerprint(path) and bool(checker)
                and self.path(checker).is_file()
                and row.get('checker_sha256') == fingerprint(self.path(checker)))

    def field_equations(self, check):
        if not check:
            return {'status': 'not_run'}
        path = self.path(check)
        if not path.is_file():
            return {'status': 'not_run'}
        outcomes, reports = [], []
        for spec in specs(path):
            found = self.records.get((path, spec['name']))
            if not found:
                outcomes.append('not_run')
                continue
            row = found[1]
            if not self.current(row, path):
                outcomes.append('unconfirmed')
                continue
            sigma = spec.get('orientation', 'either')
            allowed = [1, -1] if sigma == 'either' else [int(sigma)]
            tol = row.get('tolerance', 0)
            residuals = row.get('residuals', {})
            passing = []
            for s in allowed:
                values = residuals.get(str(s), {})
                if (s in row.get('passes_with_sigma', []) and values
                        and isinstance(tol, (float, int)) and 0 < tol <= 1e-10
                        and all(isinstance(v, (float, int)) and math.isfinite(v)
                                and 0 <= v <= tol for v in values.values())):
                    passing.append(s)
            passed = (spec.get('expect', 'pass') == 'pass' and row.get('expect') == 'pass'
                      and row.get('as_expected') is True and bool(passing)
                      and row.get('nparam', 0) > 0 and row.get('npts', 0) > 0)
            outcomes.append('pass' if passed else 'fail')
            reports.append({k: row[k] for k in ('recorded_at', 'nparam', 'npts', 'seed', 'tolerance', 'curvature') if k in row})
        status = ('fail' if 'fail' in outcomes else 'unconfirmed' if 'unconfirmed' in outcomes
                  else 'not_run' if not outcomes or 'not_run' in outcomes else 'pass')
        return {'status': status, 'method': 'local numerical sampling', 'runs': reports}

    def solution(self, solution):
        check = solution.get('check')
        field = self.field_equations(check)
        spinor = {'status': 'not_run'}
        if check:
            path = self.path(check)
            found = self.spinors.get((path, solution['id']))
            if found and path.is_file() and self.current(found[1], path):
                row = found[1]
                # This is an integrability upper bound, not a count of global Killing spinors.
                bound = row.get('kernel')
                spinor = {'status': 'recorded', 'local_upper_bound': bound,
                          'matches_listed': bound == solution.get('supercharges'),
                          'method': 'local curvature-kernel upper bound',
                          'recorded_at': row.get('recorded_at')}
        return {'field_equations': field, 'supersymmetry': spinor}
