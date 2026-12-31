"""Explorer results for independently discovered regional eigengenes."""
import gzip
import json
from pathlib import Path
import pandas as pd
import streamlit as st

OUTCOMES = {'Unadjusted cognitive slope': 'slope_ref', 'Global cognitive score': 'cogn_global'}


def run_view(directory: Path, manifest: dict):
    slug = manifest['slug']
    n_models = manifest['n_models']
    default_view = 'Networks' if n_models else 'Phenotype associations'
    views = ['Phenotype associations', 'Networks']
    if manifest.get('unscreened'):
        views.append('All modules')
    requested = st.query_params.get('view', default_view)
    view = st.sidebar.radio('Analysis', views, index=views.index(requested) if requested in views else views.index(default_view),key=slug+'_analysis')
    if view == 'All modules':
        records = json.loads(gzip.decompress((directory/manifest['unscreened']).read_bytes()))
        selected = st.selectbox('Network outcome', list(OUTCOMES),index=int(st.query_params.get('outcome')=='cogn_global'),key=slug+'_unscreened_target')
        fit = next(r for r in records if r['outcome']==OUTCOMES[selected])
        st.title(manifest['label'])
        st.caption(f"All {fit['k']} regional eigengenes and 32 clinical or cell-signature predictors entered simultaneously. Parent cap 4, all node families, {fit['n']} donors. Direct BIC weights cover {fit['eligible_sets']:,} parent sets.")
        st.subheader('Matched module positions')
        st.dataframe(pd.DataFrame(fit['matched']),hide_index=True)
        node = st.selectbox('Inspect a node', [fit['outcome']]+[r['node'] for r in fit['direct']],key=slug+'_all_node')
        best_edges = [(s,t) for s,t,used,_,_ in fit['upstream'] if used]
        best_edges += [(s,fit['outcome']) for s in fit['parents']]
        connected=[(s,t) for s,t in best_edges if node in (s,t)]
        dot='digraph { rankdir=LR; '+json.dumps(node)+'; '+' '.join(json.dumps(s)+' -> '+json.dumps(t)+';' for s,t in connected)+' }'
        st.graphviz_chart(dot)
        st.caption(f"Upstream mixing check {'passed' if fit['diagnostic_pass'] else 'failed'}. Split R-hat {fit['score_split_rhat']:.3f}. Maximum between-chain edge-frequency difference {fit['max_edge_frequency_gap']:.1%}. This all-module fit reports exact direct-edge weights and two upstream chains. Donor-bootstrap frequencies are available for the Top-K grid.")
        with st.expander('All direct cognitive edges'):
            st.dataframe(pd.DataFrame(fit['direct']).sort_values('bic_weight',ascending=False),hide_index=True)
        st.download_button('Download both unscreened networks (compressed JSON)',(directory/manifest['unscreened']).read_bytes(),file_name='unscreened.json.gz')
        return
    if view == 'Networks' and n_models and not manifest['complete']:
        records = json.loads((directory/manifest['opening_models']).read_text())
        selected = st.selectbox('Network outcome', list(OUTCOMES),index=int(st.query_params.get('outcome')=='cogn_global'),key=slug+'_opening_outcome')
        model = next(r for r in records if r['outcome'] == OUTCOMES[selected])
        st.title(manifest['label'])
        st.caption('Top 40 modules, parent cap 4, all node families, 272 matched discovery donors. These first fits use exact cognitive BIC weights and two upstream graph chains.')
        if 'raw_direct' in manifest:
            with st.expander('Direct cognitive edges across 540 original-PC1 configurations'):
                st.caption('These exact results cover six Top-K sizes and five parent caps. Upstream paths shown below correspond to the Top 40, cap 4 opening network.')
                raw = pd.read_table(directory/manifest['raw_direct'])
                variants = list(raw.arm.unique())
                arm = st.selectbox('Input variant',variants,key=slug+'_rawarm')
                k = st.selectbox('Top modules',sorted(raw.k.unique()),index=1,key=slug+'_rawk')
                cap = st.selectbox('Parent cap',sorted(raw.cap.unique()),index=2,key=slug+'_rawcap')
                hit = raw[(raw.outcome==OUTCOMES[selected]) & (raw.arm==arm) & (raw.k==k) & (raw.cap==cap)]
                if 'bootstrap_frequency' in hit:
                    st.caption('Bootstrap frequency is the fraction of 1,000 study-stratified donor resamples selecting this module as a direct parent of cognition.')
                st.dataframe(hit[[c for c in ['CT_node','node','screen_rank','eligible','MAP_direct','bic_weight','bootstrap_frequency','selected_parents'] if c in hit]],hide_index=True)
                st.download_button('Download matched direct-edge results', (directory/manifest['raw_direct']).read_bytes(),file_name=manifest['raw_direct'])
        st.subheader('Direct parents in the best network')
        graph = 'digraph { rankdir=LR; ' + ' '.join(json.dumps(p)+' -> '+json.dumps(model['outcome'])+';' for p in model['parents']) + ' }'
        st.graphviz_chart(graph)
        st.subheader('Matched module positions')
        st.dataframe(pd.DataFrame(model['matched']), hide_index=True)
        diag = model['diagnostics']
        st.caption(f"Upstream mixing check {'passed' if diag['diagnostic_pass'] else 'failed'}. Split R-hat {diag['score_split_rhat']:.3f}. Maximum between-chain edge-frequency difference {diag['max_edge_frequency_gap']:.1%}. Paths describe the best sampled graph.")
        st.download_button('Download the two opening networks and diagnostics', (directory/manifest['opening_models']).read_bytes(), file_name='opening_models.json')
        return
    if view == 'Networks' and n_models:
        from additional_network_view import run_additional_view
        with st.expander('Download network results and stability checks'):
            for name, label in [('matched_network_positions.tsv.gz','All matched module positions and paths'),
                                ('matched_network_summary.tsv','Matched nodes across the grid'),
                                ('configurations.tsv','All model configurations'),
                                ('direct_cognitive_parents.tsv.gz','All direct-edge BIC weights and bootstrap frequencies'),
                                ('upstream_diagnostics.tsv','Upstream chain diagnostics'),
                                ('paired_ablations.tsv','Paired comparisons of input variants')]:
                st.download_button(label, (directory/name).read_bytes(), file_name=name, key=slug+name)
        run_additional_view(directory, manifest)
        return
    st.title(manifest['label'])
    if view == 'Networks':
        st.info('Network fitting is in progress. Phenotype associations and candidate screening ranks are available.')
        return
    selected = st.selectbox('Phenotype', list(OUTCOMES), index=int(st.query_params.get('outcome')=='cogn_global'), key=slug+'_assoc_outcome')
    outcome = OUTCOMES[selected]
    data = pd.read_table(directory/'associations.tsv')
    matched = pd.read_table(directory/'matched_module_associations.tsv')
    shared_file=manifest.get('shared_donor_associations')
    use_shared=shared_file and st.radio('Donors for correlations', ['Available for this phenotype','Measured for both phenotypes'], horizontal=True,key=slug+'_cohort')=='Measured for both phenotypes'
    if use_shared:
        shared=pd.read_table(directory/shared_file)
        keys=['node','outcome']
        estimates=shared.columns.difference(keys)
        data=data.drop(columns=estimates).merge(shared,on=keys,validate='one_to_one')
        matched=matched.drop(columns=estimates).merge(shared,on=keys,validate='many_to_one')
    data = data[data.outcome == outcome].sort_values('spearman_rho_rank')
    matched = matched[matched.outcome == outcome]
    n = int(data.n.iloc[0])
    available='measured for both outcomes' if use_shared else 'with this outcome available'
    st.caption(f'{len(data)} fixed regional eigengenes. Correlations use {n} of 464 three-region discovery donors, {available}. '
               'Marginal ranks use absolute Spearman correlation. BH q-values cover both outcomes within this folder. '
               'Network screening uses 272 matched donors, adjusts for demographics, amyloid and tau, and defers redundant eigengenes.')
    metrics = ['node','spearman_rho','spearman_rho_rank','spearman_p_BH_both_outcomes',
               'pearson_r','BN_screen_rank','redundancy_deferred']
    st.subheader('Matches to M1313, M661 and M660')
    membership=[c for c in ['shared_genes','CT_genes_in_region','regional_module_genes','contains_KALRN','contains_EML6'] if c in matched]
    st.dataframe(matched[['CT_node','node','match_rank','Jaccard',*membership,*metrics[1:]]],hide_index=True)
    st.subheader('All module associations')
    st.dataframe(data[metrics],hide_index=True)
    if use_shared:
        st.download_button('Download matched modules for this phenotype',matched.to_csv(sep='\t',index=False),file_name=f'shared_donors_matched_{outcome}.tsv')
    else:
        for file, text in [('matched_module_associations.tsv','Download matched modules'),('associations.tsv','Download all associations')]:
            st.download_button(text,(directory/file).read_bytes(),file_name=file)
    if shared_file:
        st.download_button('Download correlations on donors measured for both phenotypes',(directory/shared_file).read_bytes(),file_name=shared_file)
