"""Package the outcome heatmaps and displayed-edge correlations from aggregate TSVs."""

import argparse
import gzip
import json
from pathlib import Path
import re

import pandas as pd

from prepare_additional_networks import DATASETS, DISCOVERY_SLUG, VALIDATION_SLUG, pack


def read_block(directory, block):
    return json.loads(gzip.decompress(b''.join((directory/name).read_bytes() for name in block['files'])))


def prepare(directory, tables):
    path = directory/'manifest.json'
    manifest = json.loads(path.read_text())
    nodes = read_block(directory,manifest['common'])['nodes']
    indices = {n['id']:i for i,n in enumerate(nodes)}
    models = {model['model']:model for target in manifest['targets']
              for model in read_block(directory,target['outcome'])['models']}
    direct = pd.read_csv(tables/'outcome_edges.tsv.gz',sep='\t',
                         usecols=['group','source','target','rank_r','bootstrap_n','eligible_n'])
    assert set(models) == set(direct.group)
    assert not direct.duplicated(['group','source']).any()
    lookup = pd.Series({k:nodes[m['target']]['id'] for k,m in models.items()})
    assert direct.target.eq(direct.group.map(lookup)).all()
    assert direct.rank_r.between(-1,1).all()
    assert direct.bootstrap_n.between(0,100).all() and direct.eligible_n.between(0,100).all()
    assert direct.bootstrap_n.le(direct.eligible_n).all()
    direct['node'] = direct.source.map(indices).astype(int)
    assert not direct.target.str.startswith('Demo:').any()
    by_model = {key:list(zip(g.node,g.rank_r.round(4),g.bootstrap_n,g.eligible_n))
                for key,g in direct.groupby('group',sort=False)}
    target_ids = {n['id']:i for i,n in enumerate(nodes)}
    direct_blocks = {}
    for target in manifest['targets']:
        index = target_ids[target['id']]
        values = {k:by_model[k] for k,m in models.items() if m['target']==index}
        assert len(values)==target['n_models']
        direct_blocks[target['id']] = pack(directory,f'visual_outcome_{index:02d}',values)

    upstream = pd.read_csv(tables/'upstream_edges.tsv.gz',sep='\t',
                           usecols=['group','source','target','rank_r','inclusion','MAP','bootstrap_n'])
    assert upstream.group.map(lambda x: bool(re.fullmatch(r'\d{2,4}u\d+',x))).all()
    assert not upstream.target.str.startswith('Demo:').any()
    upstream = upstream.loc[upstream.MAP.eq(1)|upstream.bootstrap_n.gt(0)|upstream.inclusion.ge(.01)].copy()
    upstream['cohort'] = upstream.group.str.split('u',n=1).str[0]
    # Reused candidate pairs in the same donor mask have the same marginal r.
    grouping = ['cohort','source','target']
    spread = upstream.groupby(grouping).rank_r.agg(['min','max'])
    assert spread['max'].sub(spread['min']).abs().max()<1e-8
    assert upstream.rank_r.between(-1,1).all()
    assert set(upstream.cohort).issubset(manifest['upstream'])
    upstream = upstream.drop_duplicates(grouping)
    # Use the packed ordered pair of node indices as the key.
    upstream['edge'] = upstream.source.map(indices).astype(int)*len(nodes)+upstream.target.map(indices).astype(int)
    upstream_corr = {k:list(zip(g.edge,g.rank_r.round(4))) for k,g in upstream.groupby('cohort')}
    manifest['outcome_visuals'] = {
        'definition':'Pearson correlation of rank-normal scores on the fitted sample',
        'heatmaps':direct_blocks,
        'edge_correlations':pack(directory,'visual_upstream',upstream_corr),
        'n_outcome_candidate_rows':len(direct),
        'n_displayable_upstream_pairs':len(upstream),
    }
    path.write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    print(f"{directory.name}: {len(direct):,} outcome rows, {len(upstream):,} distinct upstream pairs.")


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tables',type=Path)
    parser.add_argument('--validation',action='store_true')
    args=parser.parse_args()
    prepare(DATASETS/(VALIDATION_SLUG if args.validation else DISCOVERY_SLUG),args.tables)
