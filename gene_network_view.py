"""Streamlit entry point for the aggregate M1313 gene-network datasets."""
import base64
import gzip
import json
from pathlib import Path

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components
from additional_network_view import read_block


@st.cache_data(show_spinner=False,max_entries=4)
def gene_document(directory,manifest,variant):
    payload=read_block(directory,manifest['common'])
    payload.update(read_block(directory,variant['data']))
    encoded=json.dumps(payload,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode()
    packed=base64.b64encode(gzip.compress(encoded,compresslevel=2,mtime=0)).decode()
    return (directory/manifest['viewer']).read_text().replace('%%AGGREGATE_DATA%%',packed)


def run_gene_view(directory: Path,manifest: dict):
    slug=manifest['slug']
    st.title(manifest['label'])
    st.caption(f"{manifest['n_models']} fitted networks in {manifest['donor_n']} matched ROSMAP donors. "
               +manifest['selection_note'])
    options={t['label']:t for t in manifest['targets']}
    requested=st.query_params.get('outcome','slope_ref')
    idx=next((i for i,t in enumerate(options.values()) if t['id']==requested),0)
    with st.sidebar:
        label=st.selectbox('Outcome',list(options),index=idx,key=slug+'_outcome')
        variants={v['label']:v for v in options[label]['variants']}
        requested_arm=st.query_params.get('inputs','all__raw_expression')
        idx=next((i for i,v in enumerate(variants.values()) if v['id']==requested_arm),0)
        arm=st.selectbox('Network inputs',list(variants),index=idx,key=slug+'_inputs')
    with st.expander('Gene rankings, targets and protein families'):
        st.caption('kME is the Pearson correlation with the frozen whole-module PC1 in 464 discovery donors. '
                   'Target flags come from the CINDERellA annotation snapshot. All 90 flagged genes have an IUPHAR ID. '
                   'Protein-family labels come from UniProtKB/Swiss-Prot release 2026_04. An empty label indicates missing annotation.')
        ranked=pd.read_csv(directory/'gene_roster.tsv',sep='\t',keep_default_na=False)
        st.dataframe(ranked[['roster_rank','rank_abs_kME','regional_rank','hgnc_symbol','region','kME','ensembl_gene_id',
                             'is_known_drug_target','uniprot_protein_families','app_functional_classes','same_region_BRETIGEA_marker_for']],
                     hide_index=True,use_container_width=True)
        for filename,caption in [('module_gene_region_kme.tsv','Full M1313 gene–region ranking'),('known_targets.tsv','90 unique flagged targets'),
                                 ('gene_roster.tsv','Network input order'),('high_correlation_pairs.tsv','Highly correlated gene–region pairs')]:
            st.download_button(caption,(directory/filename).read_bytes(),file_name=filename,mime='text/tab-separated-values',key=slug+filename)
    with st.expander('Network tables and fit diagnostics'):
        for filename,label_text in [('configurations.tsv','Model configurations'),('direct_cognitive_parents.tsv.gz','Direct cognitive edges (compressed TSV)'),
                                    ('upstream_diagnostics.tsv','Upstream diagnostics by configuration'),('paired_ablations.tsv','Paired comparisons of input variants')]:
            st.download_button(label_text,(directory/filename).read_bytes(),file_name=filename,key=slug+filename)
        if filename:=manifest.get('roster_comparison'):
            st.download_button('Overall versus balanced ranking (paired draws)',(directory/filename).read_bytes(),
                               file_name=filename,key=slug+filename)
    components.html(gene_document(directory,manifest,variants[arm]),height=2650,scrolling=True)
