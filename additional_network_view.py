"""Show the approved, aggregate-only Paper 1 network explorer."""

import base64
import gzip
import hashlib
import json
from pathlib import Path

import streamlit as st
import streamlit.components.v1 as components


def read_block(directory, block):
    binary = b''.join((directory/name).read_bytes() for name in block['files'])
    if hashlib.sha256(binary).hexdigest() != block['sha256']:
        raise ValueError('Network data checksum mismatch.')
    return json.loads(gzip.decompress(binary))


@st.cache_data(show_spinner=False,max_entries=2)
def build_document(directory: Path, manifest: dict, target: dict) -> str:
    data = read_block(directory,manifest['common'])
    data.update(read_block(directory,target['outcome']))
    needed = set(target['upstream_groups'])
    data['upstreamEdges'] = {}
    for key in target['upstream_blocks']:
        block = read_block(directory,manifest['upstream'][key])
        data['upstreamEdges'].update((group,edges) for group,edges in block.items() if group in needed)
    raw = json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode()
    packed = base64.b64encode(gzip.compress(raw,compresslevel=3,mtime=0)).decode()
    return (directory/manifest['viewer']).read_text().replace('%%AGGREGATE_DATA%%',packed)


def run_additional_view(directory: Path, manifest: dict) -> None:
    by_label = {target['label']:target for target in manifest['targets']}
    requested = st.query_params.get('outcome','slope_ref')
    default = next((i for i,target in enumerate(by_label.values()) if target['id']==requested),0)
    st.title(manifest['label'])
    st.caption(f"{manifest['n_models']:,} fitted networks across {len(by_label)} outcomes. The graph shows aggregate network results.")
    if 'validation_panels' in manifest:
        st.caption('The validation fits use donors who lacked at least one brain region and were excluded from module discovery. Select a tissue-coverage group under **Validation panel**.')
    with st.sidebar:
        outcome = st.selectbox('Outcome',list(by_label),index=default,key=manifest['slug']+'_outcome')
    target = by_label[outcome]
    st.caption(f"{target['n_models']:,} network configurations for {outcome}.")
    with st.spinner('Loading the network explorer…'):
        components.html(build_document(directory,manifest,target),height=1180,scrolling=True)
