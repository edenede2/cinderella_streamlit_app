"""Look up and show gene–region counts for whole-module eigengenes."""

import json
from pathlib import Path
import re

import pandas as pd
import streamlit as st

from regional_enrichment import show_regional_enrichment

ASSET = Path(__file__).resolve().parent / 'assets/rosmap_global_composition.json'
ARCHIVED_TISSUES = {'AC': 'AC', 'MFBA9BA46': 'DLPFC', 'PCGBA23': 'PCG',
                    'VH': 'VH', 'SMA': 'SMA', 'QUAD': 'QUAD'}
WHOLE_NODE = re.compile(r'^(?:(?:CT|TS):)?(M\d+)(?::global)?$', re.IGNORECASE)


@st.cache_data(show_spinner=False)
def rosmap_composition():
    return json.loads(ASSET.read_text(encoding='utf-8'))


def whole_module_id(node):
    match = WHOLE_NODE.fullmatch(str(node))
    return match[1].upper() if match else None


def archived_composition(module_ann, node_labels):
    columns = [name for name in ARCHIVED_TISSUES if name in module_ann]
    if not columns or 'cluster_id' not in module_ann:
        return {}
    modules = {key for node in node_labels if (key := whole_module_id(node))}
    matches = module_ann.loc[module_ann.cluster_id.notna(), ['cluster_id', *columns]].copy()
    matches['cluster_id'] = matches.cluster_id.map(lambda key: f'M{int(key)}')
    map_rows = {}
    for row in matches.drop_duplicates().itertuples(index=False):
        if row.cluster_id not in modules or any(pd.isna(getattr(row, col)) for col in columns):
            continue
        counts = {ARCHIVED_TISSUES[col]: int(getattr(row, col)) for col in columns}
        if sum(counts.values()) > 0:
            map_rows[row.cluster_id] = counts
    return map_rows


def show_composition(records, key, preferred=None, enrichment_partition='rosmap'):
    if not records:
        return
    modules = sorted(records, key=lambda name: int(name[1:]))
    default = modules.index(preferred) if preferred in modules else 0
    with st.expander('Module composition by region', expanded=preferred in modules):
        selected = st.selectbox('Module to inspect', modules, index=default, key=key)
        counts = records[selected]
        total = sum(counts.values())
        rows = pd.DataFrame({'Region': list(counts), 'Features': list(counts.values()),
                             'Share (%)': [100 * value / total for value in counts.values()]})
        st.caption(f'{selected} · {total:,} gene–region features')
        st.dataframe(rows, hide_index=True, use_container_width=True,
                     column_config={'Share (%)': st.column_config.ProgressColumn('Share of module',
                                    min_value=0, max_value=100, format='%.1f%%')})
        show_regional_enrichment(selected,key,enrichment_partition)
