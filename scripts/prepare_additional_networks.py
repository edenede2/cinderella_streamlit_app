"""Package the checked standalone Paper 1 explorer for Cinderella Explorer."""

import argparse
import base64
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re

DATASET = Path(__file__).resolve().parents[1] / 'data/datasets/paper1_additional_bn'
PART_BYTES = 640 * 1024
LABEL = 'Additional results · 2026-12-02'
OUTCOME_LABELS = {
    'slope_ref': 'Unadjusted cognitive decline (slope_ref)',
    'LME_slope_last5': 'LME slope · last5',
    'LME_slope_last7': 'LME slope · last7',
    'LME_slope_last9': 'LME slope · last9',
    'slope_resid': 'Residual slope component',
    'slope_path': 'Pathology slope component',
}
OUTCOMES = {
    'slope_ref', 'cogn_global', 'cogng_demog_slope', 'cogng_path_slope', 'slope_resid', 'slope_path',
    'LME_slope_last5', 'LME_slope_last7', 'LME_slope_last9', 'amylsqrt_est_8reg', 'tangsqrt_est_8reg', 'gpath',
}
NODE = re.compile(r'(?:CT|TS):M\d+:(?:Global|(?:AC|DLPFC|PCG)(?:(?:\+(?:AC|DLPFC|PCG))?| distinct))|Demo:(?:age|sex|education|study)|Cell:(?:AC|DLPFC|PCG):(?:ast|end|mic|neu|oli|opc)')
MODEL_FIELDS = set('model upstream target sample view demographics cells pathology screen n parents exact_parent_set_n N_boot MAP_weight n_ct_modules n_ts_modules n_ct_nodes n_ts_nodes MAP_component_nodes MAP_component_edges MAP_max_depth'.split())


def validate(data):
    assert set(data) == {'nodes','views','models','outcomeEdges','upstreamEdges'}
    nodes = data['nodes']
    assert all(set(n) in ({'id','kind','label'},{'id','kind','label','genes'}) for n in nodes)
    assert all(n['id'] in OUTCOMES or NODE.fullmatch(n['id']) for n in nodes)
    assert not any('@' in n['label'] for n in nodes)
    models = data['models']
    assert all(set(m) == MODEL_FIELDS for m in models)
    assert len(models) == 3536 and len(data['views']) == 12
    assert {nodes[m['target']]['id'] for m in models} == OUTCOMES
    for key in ('outcomeEdges','upstreamEdges'):
        groups = data[key]
        assert all(re.fullmatch(r'\d{2}[mu]\d+', key) for key in groups)
        for edges in groups.values():
            for a,b,map_edge,boot,eligible,inclusion,bits in edges:
                assert 0 <= a < len(nodes) and 0 <= b < len(nodes)
                assert not nodes[b]['id'].startswith('Demo:')
                assert map_edge in (0,1) and 0 <= boot <= eligible <= 100
                assert inclusion is None or 0 <= inclusion <= 1
                assert re.fullmatch('[0-9a-f]{1,25}',bits) and int(bits,16).bit_count() == boot


def pack(directory, name, obj):
    raw = json.dumps(obj, ensure_ascii=False, separators=(',',':'), allow_nan=False).encode()
    binary = gzip.compress(raw, compresslevel=6, mtime=0)
    files = []
    for i,pos in enumerate(range(0,len(binary),PART_BYTES)):
        filename = f'{name}.{i:02d}.gzpart'
        (directory/filename).write_bytes(binary[pos:pos+PART_BYTES])
        files.append(filename)
    return {'files':files,'sha256':hashlib.sha256(binary).hexdigest()}


def prepare(source, dest):
    raw = source.read_bytes()
    html = raw.decode()
    pattern = r'(<script id="aggregate" type="application/octet-stream">)([A-Za-z0-9+/=]+)(</script>)'
    match = re.search(pattern,html)
    assert match
    data = json.loads(gzip.decompress(base64.b64decode(match[2],validate=True)))
    validate(data)
    assert not re.search(r'<script[^>]+\bsrc=|<link[^>]+\bhref=',html,re.I)
    template = html[:match.start(2)]+'%%AGGREGATE_DATA%%'+html[match.end(2):]
    dest.mkdir(parents=True,exist_ok=True)
    template = re.sub(r'<title>[^<]*</title>', f'<title>{LABEL}</title>', template, count=1)
    template = re.sub(r'<h1>[^<]*</h1>', f'<h1>{LABEL}</h1>', template, count=1)
    template = re.sub(r'(<h1>[^<]*</h1>\s*)<p>[^<]*</p>',
                      r'\1<p>Explore the CT and TS module networks and their connections to each outcome.</p>',
                      template, count=1)
    (dest/'viewer.html').write_text(template)
    for node in data['nodes']:
        if node['id'] in OUTCOME_LABELS:
            node['label'] = OUTCOME_LABELS[node['id']]
    upstream = defaultdict(dict)
    for key,edges in data['upstreamEdges'].items():
        upstream[key[:2]][key] = edges
    releases = {key:pack(dest,f'upstream_{key}',edges) for key,edges in upstream.items()}
    by_target = defaultdict(list)
    for model in data['models']:
        by_target[model['target']].append(model)
    choices = []
    for index,models in by_target.items():
        node = data['nodes'][index]
        blocks = sorted({model['upstream'][:2] for model in models})
        keys = {model['upstream'] for model in models}
        body = {'models':models,'outcomeEdges':{m['model']:data['outcomeEdges'][m['model']] for m in models}}
        choices.append(dict(id=node['id'],label=node['label'],n_models=len(models),
                            outcome=pack(dest,f'outcome_{index:02d}',body),upstream_blocks=blocks,
                            upstream_groups=sorted(keys)))
    common = pack(dest,'common',{key:data[key] for key in ('nodes','views')})
    manifest = {'slug':dest.name,'label':LABEL,'viewer':'viewer.html','upstream':releases,'targets':choices,
                'common':common,'source_sha256':hashlib.sha256(raw).hexdigest(),
                'n_models':len(data['models'])}
    (dest/'manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    print(f"Packaged {manifest['n_models']} models and {len(choices)} outcomes.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    args = parser.parse_args()
    prepare(args.source,DATASET)
