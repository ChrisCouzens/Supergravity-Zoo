"""Validated descriptive annotations, kept separate from executable physics inputs."""
import copy
import json
import re
from pathlib import Path
import jsonschema
from common import ROOT, load_yaml


def enrich_ads(ads_all, refs, directory=None):
    directory = Path(directory or ROOT / 'ads/metadata')
    schema = json.loads((ROOT / 'schema/ads-metadata.schema.json').read_text())
    validator = jsonschema.Draft202012Validator(schema)
    enriched = copy.deepcopy(ads_all)
    for path in sorted(directory.glob('*.yaml')):
        meta = load_yaml(path)
        validator.validate(meta)
        if path.stem not in enriched:
            raise ValueError(f'{path}: no matching AdS theory')
        ads = enriched[path.stem]
        if meta['theory'] != ads['theory']:
            raise ValueError(f'{path}: theory does not match the catalogue')
        def references(value):
            if isinstance(value, dict):
                if 'reference' in value and value['reference'] not in refs:
                    raise ValueError(f'{path}: unknown reference {value["reference"]}')
                for child in value.values():
                    references(child)
            elif isinstance(value, list):
                for child in value:
                    references(child)
            elif isinstance(value, str):
                for group in re.findall(r'\[([A-Za-z0-9]+(?:, ?[A-Za-z0-9]+)*)\]', value):
                    for key in re.split(r', ?', group):
                        if re.fullmatch(r'[A-Za-z]+[0-9]{2}[a-z]?', key) and key not in refs:
                            raise ValueError(f'{path}: unknown reference {key}')
        references(meta)
        dimensions = {d['id']: d for d in ads['dimensions']}
        for dim_id, item in meta['dimensions'].items():
            if dim_id not in dimensions:
                raise ValueError(f'{path}: unknown dimension {dim_id}')
            dim = dimensions[dim_id]
            excluded = item['classification']['kind'] == 'non_existence'
            if excluded != (dim['status'] == 'none'):
                raise ValueError(f'{path}: {dim_id}: non-existence metadata must match the dimension status')
            for key in ('summary', 'status_text', 'classification', 'non_existence'):
                if key in item:
                    dim[key] = copy.deepcopy(item[key])
            matched = set()
            for case_meta in item['cases']:
                matches = [c for c in dim['cases'] if case_meta['match_reference'] in c.get('references', [])]
                if len(matches) != 1:
                    raise ValueError(f'{path}: case reference {case_meta["match_reference"]} must match exactly one case')
                case = matches[0]
                if id(case) in matched:
                    raise ValueError(f'{path}: duplicate metadata for the same case')
                matched.add(id(case))
                for key in ('summary', 'display_name', 'classification'):
                    if key in case_meta:
                        case[key] = copy.deepcopy(case_meta[key])
            if len(matched) != len(dim['cases']):
                raise ValueError(f'{path}: every case in {dim_id} needs classification assumptions')
            solutions = {s['id']: s for c in dim['cases'] for s in c.get('solutions', [])}
            if set(solutions) != set(item['solutions']):
                missing = set(solutions) - set(item['solutions'])
                extra = set(item['solutions']) - set(solutions)
                raise ValueError(f'{path}: {dim_id}: metadata coverage mismatch; missing {sorted(missing)}, unknown {sorted(extra)}')
            for sid, properties in item['solutions'].items():
                solutions[sid]['global_properties'] = copy.deepcopy(properties)
    return enriched
