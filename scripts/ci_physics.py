"""Plan, run and reuse content-addressed physics checks for GitHub Actions.

Only successful receipts with matching input/dependency fingerprints and intact
report files are reusable. This module uses only the Python standard library so
planning and cache inspection do not require the scientific dependencies.
"""
import argparse
import ast
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = 1
CACHE = ROOT / 'work/physics-cache'
PLAN = ROOT / 'work/physics-plan.json'
GROUPS = {'iib': 2, 'iib-numeric': 1, 'iia': 2, 'm11': 4, 'five': 1, 'm11-calibration': 1}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def local_modules(module, root):
    parts = module.split('.')
    for base in (root, root / 'scripts'):
        # Include package initialisers as well as the imported module.
        for n in range(1, len(parts) + 1):
            package = base.joinpath(*parts[:n], '__init__.py')
            if package.is_file():
                yield package
        path = base.joinpath(*parts).with_suffix('.py')
        if path.is_file():
            yield path


def dependencies(seeds, root):
    """Follow local Python imports, including imports inside functions.

    m11's dynamic import of iib.py is supplied explicitly as a seed below.
    """
    pending, found = list(seeds), set()
    while pending:
        path = Path(pending.pop())
        if path in found:
            continue
        if not path.is_file():
            raise ValueError(f'Missing physics input: {path}')
        found.add(path)
        if path.suffix != '.py':
            continue
        tree = ast.parse(path.read_text(encoding='utf-8'), filename=str(path))
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                module = node.module or ''
                if node.level:
                    package = list(path.relative_to(root).parts[:-1])
                    package = package[:len(package) - node.level + 1]
                    module = '.'.join(package + ([module] if module else []))
                names = [module] + [module + '.' + a.name for a in node.names if a.name != '*']
            for name in names:
                pending.extend(local_modules(name, root))
    return found


def calibration_files(root):
    path = root / 'scripts/calibrate_killing11.py'
    for node in ast.parse(path.read_text()).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'cases' for t in node.targets):
            return sorted({root / row[0] for row in ast.literal_eval(node.value)})
    raise ValueError('Cannot find calibration inputs; refusing to reuse calibration results')


def describe(root=ROOT, runtime=None):
    root = Path(root)
    runtime = runtime or {'python': list(sys.version_info[:2]), 'system': platform.system(),
                          'image': os.environ.get('ImageOS', platform.system()), 'machine': platform.machine()}
    jobs = []
    common = [root / 'scripts/ci_physics.py', root / 'requirements.txt', root / 'theories.yaml']
    for group, shards in GROUPS.items():
        if group in ('iib', 'iib-numeric', 'iia', 'm11'):
            theory = 'iib' if group == 'iib-numeric' else group
            folders = ['examples', 'controls'] + ([] if group == 'iib-numeric' else ['ads'])
            if group == 'm11':
                folders.append('general')
            files = sorted(p for folder in folders for p in (root / theory / folder).glob('*.json'))
            seeds = common + [root / f'scripts/check_{theory}.py', root / f'zoo/{theory}.py']
            if theory == 'm11':
                seeds.append(root / 'zoo/iib.py')
            data = root / 'ads' / ({'m11': 'm-theory'}.get(theory, theory) + '.yaml')
            if group != 'iib-numeric':
                seeds.append(data)
        elif group == 'five':
            files = []
            seeds = common + [root / 'scripts/verify.py', root / 'scripts/controls.py', root / 'theories.yaml']
            seeds += list((root / 'solutions').glob('*/solution.py')) + list((root / 'solutions').glob('*/record.yaml'))
            seeds += list((root / 'classifications').glob('*.yaml')) + list((root / 'classifications/checks').glob('*.py'))
        else:
            files = calibration_files(root)
            seeds = common + [root / 'scripts/calibrate_killing11.py', root / 'zoo/iib.py']
        dep = dependencies(seeds, root)
        for shard in range(shards):
            # Stable buckets avoid rerunning unrelated shards when a file is added or removed.
            selected = [p for p in files if int(hashlib.sha256(p.relative_to(root).as_posix().encode()).hexdigest(), 16) % shards == shard]
            inputs = sorted(dep | set(selected))
            manifest = {p.relative_to(root).as_posix(): digest(p) for p in inputs}
            identity = {'schema': SCHEMA, 'group': group, 'shard': shard, 'shards': shards,
                        'runtime': runtime, 'inputs': manifest}
            key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
            jobs.append({'id': f'{group}-{shard}', 'group': group, 'shard': shard, 'shards': shards,
                         'key': key, 'files': [p.relative_to(root).as_posix() for p in selected]})
    fingerprint = hashlib.sha256(json.dumps([j['key'] for j in jobs]).encode()).hexdigest()
    return {'schema': SCHEMA, 'fingerprint': fingerprint, 'jobs': jobs}


def reports_for(job):
    if job['group'] == 'five':
        return ['verification.json']
    if job['group'] == 'm11-calibration':
        return ['calibration.log']
    return ['report.json']


def reusable(job, cache=CACHE):
    folder = Path(cache) / job['id']
    try:
        receipt = json.loads((folder / 'receipt.json').read_text())
        return (receipt.get('schema') == SCHEMA and receipt.get('key') == job['key']
                and receipt.get('success') is True
                and set(receipt.get('reports', {})) == set(reports_for(job))
                and all((folder / name).is_file() and digest(folder / name) == value
                        for name, value in receipt['reports'].items()))
    except (OSError, ValueError, KeyError):
        return False


def pending_jobs(description, cache=CACHE, force=False):
    return [j for j in description['jobs'] if force or not reusable(j, cache)]


def invalidate_pending(jobs, cache=CACHE):
    # The base artifact must not carry an old success for work being rerun.
    # If a worker fails or never uploads, the next run must retry that shard.
    for job in jobs:
        (Path(cache) / job['id'] / 'receipt.json').unlink(missing_ok=True)


def output(**values):
    path = os.environ.get('GITHUB_OUTPUT')
    if path:
        with open(path, 'a') as stream:
            for key, value in values.items():
                stream.write(f'{key}={value}\n')


def execute(command, log=None):
    print('+ ' + ' '.join(map(str, command)), flush=True)
    if log:
        with Path(log).open('w') as stream:
            proc = subprocess.Popen(list(map(str, command)), cwd=ROOT, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, bufsize=1)
            for line in proc.stdout:
                print(line, end='', flush=True)
                stream.write(line)
            if proc.wait():
                raise subprocess.CalledProcessError(proc.returncode, command)
    else:
        subprocess.run(list(map(str, command)), cwd=ROOT, check=True)


def run(job, cache=CACHE):
    folder = Path(cache) / job['id']
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'receipt.json').unlink(missing_ok=True)
    if job['group'] == 'five':
        execute([sys.executable, 'scripts/controls.py'])
        execute([sys.executable, 'scripts/verify.py', '--out', folder / 'verification.json'])
    elif job['group'] == 'm11-calibration':
        execute([sys.executable, 'scripts/calibrate_killing11.py'], log=folder / 'calibration.log')
    else:
        theory = 'iib' if job['group'] == 'iib-numeric' else job['group']
        if job['files']:
            args = [sys.executable, f'scripts/check_{theory}.py']
            if job['group'] == 'iib-numeric':
                args += ['--derivatives', 'numeric']
            execute(args + job['files'] + ['--out', folder / 'report.json'])
        else:
            (folder / 'report.json').write_text('{}\n')
    receipt = {'schema': SCHEMA, 'key': job['key'], 'success': True,
               'recorded_at': datetime.datetime.now(datetime.timezone.utc).isoformat(),
               'reports': {name: digest(folder / name) for name in reports_for(job)}}
    (folder / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')


def assemble(description, cache=CACHE, target=None):
    target = Path(target or ROOT / 'work/ci-results')
    missing = pending_jobs(description, cache)
    if missing:
        raise ValueError('Missing or stale physics evidence: ' + ', '.join(j['id'] for j in missing))
    target.mkdir(parents=True, exist_ok=True)
    reports = []
    for job in description['jobs']:
        for name in reports_for(job):
            if name.endswith('.json'):
                destination = target / ('verification.json' if name == 'verification.json' else job['id'] + '.json')
                shutil.copyfile(Path(cache) / job['id'] / name, destination)
                if name != 'verification.json':
                    reports.append(destination)
    return target / 'verification.json', reports


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command', choices=['describe', 'plan', 'invalidate', 'run', 'assemble', 'build'])
    ap.add_argument('--cache', type=Path, default=CACHE)
    ap.add_argument('--plan', type=Path, default=PLAN)
    ap.add_argument('--id')
    ap.add_argument('--key')
    ap.add_argument('--matrix', help='planner matrix whose old receipts must be invalidated')
    ap.add_argument('--force', action='store_true')
    args = ap.parse_args()
    description = describe()
    if args.command == 'describe':
        args.plan.parent.mkdir(parents=True, exist_ok=True)
        args.plan.write_text(json.dumps(description, indent=2) + '\n')
        output(fingerprint=description['fingerprint'])
        print('Physics fingerprint:', description['fingerprint'])
    elif args.command == 'plan':
        todo = pending_jobs(description, args.cache, args.force)
        matrix = {'include': [{k: j[k] for k in ('id', 'group', 'shard', 'shards', 'key')} for j in todo]}
        invalidate_pending(todo, args.cache)
        args.cache.mkdir(parents=True, exist_ok=True)
        (args.cache / 'cache-info.json').write_text(json.dumps({'schema': SCHEMA}))
        output(has_checks=str(bool(todo)).lower(), matrix=json.dumps(matrix, separators=(',', ':')))
        print('Checks to run:', ', '.join(j['id'] for j in todo) or 'none; all cached results match')
        summary = os.environ.get('GITHUB_STEP_SUMMARY')
        if summary:
            with open(summary, 'a') as stream:
                stream.write(f'## Physics verification\n\n{len(description["jobs"]) - len(todo)} matching cached shards; {len(todo)} shards to run.\n\n')
                if todo:
                    stream.write('\n'.join('- ' + j['id'] for j in todo) + '\n')
    elif args.command == 'invalidate':
        selected = {j['id'] for j in json.loads(args.matrix)['include']}
        known = {j['id'] for j in description['jobs']}
        if not selected <= known:
            raise ValueError('Unknown physics shard in invalidation request')
        invalidate_pending([j for j in description['jobs'] if j['id'] in selected], args.cache)
    elif args.command == 'run':
        job = next((j for j in description['jobs'] if j['id'] == args.id), None)
        if not job or job['key'] != args.key:
            raise ValueError('Worker inputs do not match the planner fingerprint')
        run(job, args.cache)
    else:
        results, reports = assemble(description, args.cache)
        if args.command == 'assemble':
            print('Validated all physics receipts and staged matching reports.')
            return
        command = [sys.executable, 'scripts/build.py', '--results', results]
        for path in reports:
            command += ['--ads-results', path]
        execute(command)


if __name__ == '__main__':
    main()
