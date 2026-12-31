"""Explorer results for independently discovered regional eigengenes."""
import gzip
import json
from pathlib import Path
import pandas as pd
import streamlit as st

OUTCOMES = {'Unadjusted cognitive slope': 'slope_ref', 'Global cognitive score': 'cogn_global'}


def fitted_networks(directory, manifest, sidebar_controls, *, all_modules):
    import streamlit.components.v1 as components
    from gene_network_view import gene_document

    slug=manifest['slug']
    st.title(manifest['label'])
    total=manifest['unscreened_models'] if all_modules else manifest['n_models']
    st.caption(f"{total} fitted networks in {manifest['donor_n']} matched ROSMAP donors. "
               +('All regional eigengenes enter simultaneously, with up to four parents per node.' if all_modules else
                 'Modules are ranked separately for each outcome. Redundant eigengenes enter after the initial screen.'))
    targets={t['label']:t for t in manifest['targets']}
    wanted=st.query_params.get('outcome','slope_ref')
    default=next((i for i,t in enumerate(targets.values()) if t['id']==wanted),0)
    with sidebar_controls:
        selected=st.selectbox('Outcome',list(targets),index=default,key=slug+'_target_'+str(all_modules))
        target=targets[selected]
        variants={v['label']:v for v in target['variants'] if not all_modules or v['id']=='all__raw_pc1'}
        requested=st.query_params.get('inputs','all__raw_pc1')
        index=next((i for i,v in enumerate(variants.values()) if v['id']==requested),0)
        treatment=st.selectbox('Network inputs',list(variants),index=index,key=slug+'_inputs_'+str(all_modules))
    with st.expander('Module rankings and inter-tissue matches'):
        ranked=pd.read_table(directory/'matched_module_associations.tsv')
        ranked=ranked[ranked.outcome==target['id']]
        st.dataframe(ranked[['CT_node','node','Jaccard','shared_genes','contains_KALRN','contains_EML6','spearman_rho','spearman_rho_rank','BN_screen_rank']],hide_index=True)
        st.download_button('All phenotype associations',(directory/'associations.tsv').read_bytes(),file_name='associations.tsv')
        st.download_button('All matched module associations',(directory/'matched_module_associations.tsv').read_bytes(),file_name='matched_module_associations.tsv')
    with st.expander('Network tables and fit diagnostics'):
        downloads=[('unscreened.json.gz','Both all-module networks and chain diagnostics')] if all_modules else [
            ('configurations.tsv','Model configurations'),('direct_cognitive_parents.tsv.gz','Direct cognitive edges (compressed TSV)'),
            ('upstream_diagnostics.tsv','Upstream diagnostics by configuration'),('paired_ablations.tsv','Paired comparisons of input variants'),
            ('matched_network_summary.tsv','Matched modules across configurations'),('matched_network_positions.tsv.gz','All matched positions and paths')]
        for name,label in downloads:
            st.download_button(label,(directory/name).read_bytes(),file_name=name,key=slug+name)
    if all_modules:
        spec=manifest['all_view']
        doc=gene_document(directory,{**manifest,'common':spec['common'],'viewer':spec['viewer']},{'data':spec['outcomes'][target['id']]})
    else:
        doc=gene_document(directory,manifest,variants[treatment])
    components.html(doc,height=2650,scrolling=True)


def run_view(directory: Path, manifest: dict):
    slug = manifest['slug']
    n_models = manifest['n_models']
    default_view = 'Networks' if n_models else 'Phenotype associations'
    views = ['Phenotype associations', 'Networks']
    if manifest.get('unscreened'):
        views.append('All modules')
    requested = st.query_params.get('view', default_view)
    sidebar_controls=st.sidebar.container()
    view = st.sidebar.radio('Analysis', views, index=views.index(requested) if requested in views else views.index(default_view),key=slug+'_analysis')
    if manifest.get('all_view') and view in ('Networks','All modules'):
        fitted_networks(directory,manifest,sidebar_controls,all_modules=view=='All modules')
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
