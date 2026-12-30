"""Downloadable JSON for every solution, written to _site/data/ by build.py.

Each file holds the fields in LaTeX, the public notes and references, and, where possible, the solution as explicit
expressions in SymPy syntax. The internal record (check notes, residuals, sampling details) is not included.
"""
import importlib.util, json, random, sys
from common import ROOT
from literature import referenced_keys
sys.path.insert(0, str(ROOT))

LICENCE = 'CC BY 4.0. Please cite the original papers and the Supergravity Zoo.'
HOW = {
    '5d': 'Expressions are in SymPy syntax. "metric" is the matrix g_ab and "gauge_potential" the components A_a, in the order of "coordinates". '
          '"ads_radius" is null in the ungauged theory.',
    'forms': 'Expressions are in SymPy syntax. "metric" is the line element, with dX the differential of the coordinate X. In fluxes, * between '
             'differentials is the wedge product and d(...) the exterior derivative. "definitions" are read in order and may be functions or forms. '
             '"odes", if present, define functions by first-order equations. "range" and "parameters" give values inside the coordinate chart '
             'where the solution was tested. Entries under "explicit" with several items are separate cases of the solution.',
    'iib': ' The metric is in Einstein frame unless "frame" says otherwise. F3 is the gauge-invariant combination dC2 - C0 H. '
           'If "F5_electric" is given, F5 is that form plus its Hodge dual.',
    'iia': ' The explicit expressions use ten-dimensional IIA fields; the frame is stated per case.',
}
CONVENTIONS = {
    'iib': {'summary': 'Einstein frame, signature (-,+,...,+), with the action of Polchinski, String Theory vol. 2, eq. (12.1.26).'},
}

def conventions(theory, theories):
    t = theories.get(theory, {})
    out = {k: t[k] for k in ('name', 'signature', 'einstein', 'maxwell') if t.get(k)}
    return {**out, **CONVENTIONS.get(theory, {})}

def references(keys, refs):
    return [{'key': k, **{a: b for a, b in refs[k].items() if a != 'bibtex'}} for k in keys or [] if k in refs]

def explicit_5d(sid):
    """Metric and gauge potential as strings with symbolic parameters; None if the parameters must be fixed numerically."""
    import sympy as sp
    spec = importlib.util.spec_from_file_location('sol_' + sid.replace('-', '_'), ROOT / 'solutions' / sid / 'solution.py')
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    # A parameter is declared positive only if its whole sampling range is.
    rng = random.Random(0)
    positive = {k: all(v(rng) > 0 for _ in range(60)) for k, v in m.PARAMS.items()}
    try:
        coords, g, A, ell = m.build({k: sp.Symbol(k, positive=True) if positive[k] else sp.Symbol(k, real=True) for k in m.PARAMS})[:4]
    except (NameError, TypeError):      # bubble equations solved numerically, or a choice of root
        return None
    return {'coordinates': [str(c) for c in coords], 'parameters': list(m.PARAMS),
            'metric': [[str(g[i, j]) for j in range(5)] for i in range(5)],
            'gauge_potential': [str(a) for a in A], 'ads_radius': None if ell is None else str(ell)}

def solution_5d(r, refs, theories, results):
    res = results.get(r['id'], {})
    ex = explicit_5d(r['id'])
    out = {'id': r['id'], 'name': r['name'], 'also_known_as': r.get('aka', ''), 'theory': r['theory'], 'type': r['type'],
           'supercharges': r['supercharges']['preserved'], 'of': r['supercharges']['of'],
           'verified': {'field_equations': res.get('status') == 'pass',
                        'supersymmetry': res.get('status') == 'pass' and res.get('supercharges_found') == r['supercharges']['preserved']},
           'classification': r.get('classification'), 'isometry': r['isometry'], 'parameters': r['parameters'],
           'orientation': r['orientation'], 'fields_latex': r['fields'], 'notes': r.get('notes', ''),
           'relations': r.get('relations', []), 'conventions': conventions(r['theory'], theories)}
    if ex:
        out.update(how_to_read=HOW['5d'], explicit=ex)
    return {**out, 'references': references(r['references'], refs), 'licence': LICENCE}

KEEP = ('coordinates', 'parameters', 'definitions', 'odes', 'frame', 'metric', 'dilaton', 'C0', 'F0', 'F1', 'F2', 'H', 'F3', 'F4', 'F6', 'F8', 'F10', 'F5', 'F5_electric', 'G', 'orientation')

def solution_ads(x, d, case, theory, refs, theories, evidence):
    """x: a solution as stored in ads/<theory>.yaml, with its check file."""
    out = {'id': x['id'], 'name': x['name'], 'theory': theory, 'ads_dimension': d['n'], 'class': case.get('display_name', case['name']),
           'supercharges': x['supercharges'], 'of': 32, 'fields_latex': x['fields'], 'notes': x.get('notes', ''),
           'conventions': conventions(theory, theories)}
    verification = evidence.solution(x)
    out['verification'] = verification
    out['verified'] = {'field_equations': verification['field_equations']['status'] == 'pass', 'supersymmetry': False}
    if 'global_properties' in x:
        out['global_properties'] = x['global_properties']
        out['classification_scope'] = {'dimension': d['classification'], 'case': case['classification'],
                                       'non_existence': d.get('non_existence', [])}
    if x.get('correction'):
        out['correction'] = x['correction']
    if x.get('check'):
        spec = json.loads((ROOT / x['check']).read_text(encoding='utf-8'))
        specs = spec if isinstance(spec, list) else spec.get('solutions', [spec])
        ex = [{k: s[k] for k in KEEP if k in s} for s in specs]
        out.update(how_to_read=HOW['forms'] + HOW.get(theory, ''), explicit=ex)
        if theory == 'iia' and x['check'].startswith('m11/'):
            out['conventions_of_explicit'] = conventions('11d', theories)
            out['how_to_read'] = HOW['forms'] + ' These expressions describe the eleven-dimensional lift.'
    keys = list(dict.fromkeys([*x.get('references', []), *sorted(referenced_keys(
        [out.get('global_properties'), out.get('classification_scope')], refs))]))
    return {**out, 'references': references(keys, refs), 'licence': LICENCE}

def write_all(out, recs, ads_all, refs, theories, results, evidence):
    """Write data/<page>/<id>.json, data/<page>.json for each page and data/supergravity-zoo.json."""
    groups = {'5d-minimal': [solution_5d(r, refs, theories, results) for r in recs]}
    for ads in ads_all.values():
        groups[ads['page']['file']] = [solution_ads(x, d, c, ads['theory'], refs, theories, evidence)
                                       for d in ads['dimensions'] for c in d.get('cases', []) for x in c.get('solutions', [])]
    dump = lambda p, o: (p.parent.mkdir(parents=True, exist_ok=True), p.write_text(json.dumps(o, ensure_ascii=False, indent=1), encoding='utf-8'))
    for name, sols in groups.items():
        for s in sols:
            dump(out / 'data' / name / (s['id'] + '.json'), s)
        dump(out / 'data' / (name + '.json'), {'solutions': sols})
    dump(out / 'data' / 'supergravity-zoo.json', {'title': 'Supergravity Zoo', 'licence': LICENCE, **{k: v for k, v in groups.items()}})
    return {k: len(v) for k, v in groups.items()}
