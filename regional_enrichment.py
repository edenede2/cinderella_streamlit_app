"""Render same-term regional enrichment comparisons for archived module views."""

import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd
import streamlit as st

ASSETS = Path(__file__).resolve().parent / 'assets'
ARCHIVED_PARTITIONS = {'brain_control_therapeutic_targets': 'control', 'muscles_therapeutic_targets': 'muscle'}
TERM_FILTERS = ['Regional significant terms', 'Repeated in whole and region', 'All significant terms']


def format_q(value):
    return f'{value:.3g}' if value is not None else '—'


@st.cache_data(show_spinner=False)
def load_regional_enrichment(partition):
    spec = json.loads((ASSETS/'regional_enrichment_index.json').read_text(encoding='utf-8'))[partition]
    packed = b''.join((ASSETS/file).read_bytes() for file in spec['files'])
    if hashlib.sha256(packed).hexdigest() != spec['sha256']:
        raise ValueError('Regional enrichment checksum mismatch.')
    return json.loads(gzip.decompress(packed))


def show_regional_enrichment(module, key, partition):
    data = load_regional_enrichment(partition)
    st.markdown('**Regional GO and KEGG enrichment**')
    left,right = st.columns(2)
    library = left.radio('Annotation library', ['GO','KEGG'], horizontal=True, key=f'{key}_enrichment_library')
    mode = right.selectbox('Terms to show', TERM_FILTERS, key=f'{key}_enrichment_mode')
    collection = data['libraries'][library.lower()]
    node = collection['nodes'].get(module)
    if node is None:
        reason = data.get('exclusions',{}).get(module,'Regional enrichment was unavailable for this module.')
        st.caption(reason)
        return
    regions = data['regions']
    query = st.text_input('Find a term', placeholder='Term name or ID', key=f'{key}_enrichment_query').strip().casefold()
    repeated_counts = dict.fromkeys(regions, 0)
    rows = []
    for index, whole, *qvalues in node['hits']:
        code, label, category = collection['terms'][index][:3]
        label = label.removesuffix(' - Homo sapiens (human)')
        regional_hit = any(q is not None for q in qvalues)
        repeated = [region for region,q in zip(regions,qvalues) if whole is not None and q is not None]
        for region in repeated:
            repeated_counts[region] += 1
        if (mode==TERM_FILTERS[0] and not regional_hit) or (mode==TERM_FILTERS[1] and not repeated):
            continue
        if query and query not in f'{code} {label} {category}'.casefold():
            continue
        metrics = {region: format_q(q) if tested else 'n/a' for region,q,tested in zip(regions,qvalues,node['tested'])}
        best_region = min((q for q in qvalues if q is not None), default=1.)
        row = {'Term': label, 'ID': code, 'Category': category, 'Whole q': format_q(whole),
               **{f'{region} q': q for region,q in metrics.items()}, 'Repeated in': ', '.join(repeated) or '—'}
        rows.append(((not repeated,best_region,1. if whole is None else whole,code),row))
    counts = ' · '.join(f'{region}: {n}' if tested else f'{region}: not tested'
                        for (region,n),tested in zip(repeated_counts.items(),node['tested']))
    st.caption(f"Repeated with the whole module · {counts}. Same term ID and q < {data['q_max']:g} in both scopes.")
    if rows:
        st.dataframe(pd.DataFrame([record for _,record in sorted(rows,key=lambda item:item[0])]),
                     hide_index=True, use_container_width=True, height=min(440, 42+35*len(rows)))
    else:
        st.caption('No terms match this view.')
    st.caption(f"— no significant hit · n/a no regional test. {data['note']}")
