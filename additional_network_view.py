"""Show the approved, aggregate-only Paper 1 network explorer."""

import base64
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

import streamlit as st
import streamlit.components.v1 as components

from module_composition import rosmap_composition
from regional_enrichment import load_regional_enrichment


def read_block(directory, block):
    binary = b''.join((directory/name).read_bytes() for name in block['files'])
    if hashlib.sha256(binary).hexdigest() != block['sha256']:
        raise ValueError('Network data checksum mismatch.')
    return json.loads(gzip.decompress(binary))


ASSETS = Path(__file__).resolve().parent / 'assets'
WHOLE_MODULE_VIEWERS = {'paper1_additional_bn', 'paper1_rosmap_parent_tuning',
                        'paper1_rosmap_root_sink_global', 'paper1_rosmap_expanded_pathology_global'}


def prepare_opening_view(template):
    choices = (
        ('<option value="inclusion">', '<option value="inclusion" selected>'),
        ('<input id="direct" type="number"', '<input id="direct" value="25" type="number"'),
        ('<option value="ancestors">', '<option value="ancestors" selected>'),
        ('    const dropdown = $(field);',
         "    const dropdown = $(field);\n"
         "    const opening = {screen:'40',cap:'4'}[field];\n"
         "    if (!dropdown.value && values.some(value=>String(value)===opening)) previous = opening;"),
    )
    for old, new in choices:
        if template.count(old) != 1:
            raise ValueError('Could not set the opening network controls.')
        template = template.replace(old, new, 1)
    return template.replace(' · Default for this score treatment', ' · Stability recommendation for this score treatment')


def prepare_visuals(template):
    markup = (ASSETS/'outcome_heatmaps.html').read_text(encoding='utf-8')
    script = (ASSETS/'outcome_heatmaps.js').read_text(encoding='utf-8')
    edge_options = ('<label>Edge correlation labels<select id="edge-correlation-labels">'
                    '<option value="path">Selected route</option>'
                    '<option value="all">All displayed links</option>'
                    '<option value="off">Off</option></select></label>')
    replacements = [
        ('<label>Depth<select', edge_options+'<label>Depth<select'),
        ('<button id="download">', '<button id="graph-png" type="button">Download graph PNG</button><button id="download">'),
        ('</main>', markup+'</main>'),
        ("'use strict';", "'use strict';\n"+script),
        ('  const data = await new Response(unpacked).json();',
         '  const data = await new Response(unpacked).json();\n  const visuals = bindOutcomeVisuals(data);'),
        ('    current = candidates[0];', '    current = candidates[0];\n    visuals.setModel(current);'),
        ('    const drawEdge = edge=>{', '    const edgeLabels = [];\n    const drawEdge = edge=>{'),
        ('      ctx.stroke();\n    };',
         '      ctx.stroke();\n      const mark = visuals.edgeLabel(edge,a,b,isFocus);\n      if (mark) edgeLabels.push(mark);\n    };'),
        ('    component.visible.filter(edge=>tree.has(edge)).forEach(drawEdge);',
         '    component.visible.filter(edge=>tree.has(edge)).forEach(drawEdge);\n    visuals.paintLabels(ctx,edgeLabels,font);'),
        ('draws · ${p}`', 'draws · ${p}${visuals.routeText(edge)}`'),
        ("  $('node').addEventListener('change',locateNode);",
         "  $('node').addEventListener('change',locateNode);\n  $('edge-correlation-labels').addEventListener('change',draw);"),
        ('Solid lines show one shortest route per node.',
         'You can label each displayed link with the rank-normal correlation r. Solid lines show one shortest route per node.'),
    ]
    for old,new in replacements:
        if template.count(old)!=1:
            raise ValueError('Could not attach the outcome visuals to the network viewer.')
        template = template.replace(old,new,1)
    return template


def prepare_module_composition(template):
    script = '\n'.join((ASSETS/name).read_text(encoding='utf-8')
                       for name in ('module_composition.js','regional_enrichment.js'))
    style = '\n'.join((ASSETS/name).read_text(encoding='utf-8')
                      for name in ('module_composition.css','regional_enrichment.css'))
    updates = [
        ('</style>', style+'\n</style>'),
        ("'use strict';", "'use strict';\n"+script),
        ('    const find = data.nodes[selected];',
         '    const find = data.nodes[selected];\n    showModuleComposition(pane,find,data.moduleComposition,data.moduleEnrichment);'),
    ]
    for old,new in updates:
        if template.count(old)!=1:
            raise ValueError('Could not attach regional module composition to the viewer.')
        template = template.replace(old,new,1)
    return template


def prepare_kegg_colors(template, include_go=False):
    script = (ASSETS/'kegg_network_colors.js').read_text(encoding='utf-8')
    go_modes = ('<option value="go">GO enrichment</option>'
                '<option value="kegg-go" selected>KEGG + GO enrichment</option>') if include_go else ''
    go_field = ('<label id="go-aspect-field" hidden>GO aspect<select id="go-aspect">'
                '<option value="all">All aspects</option><option value="Biological process">Biological process (BP)</option>'
                '<option value="Cellular component">Cellular component (CC)</option>'
                '<option value="Molecular function">Molecular function (MF)</option>'
                '</select></label>'
                '<label id="go-search-field" hidden>Find GO term'
                '<input id="go-term-filter" type="search" placeholder="GO term name or ID"></label>'
                '<label id="go-term-field" hidden>GO term<select id="go-term"></select></label>'
                if include_go else '')
    kegg_selected = '' if include_go else ' selected'
    options = ('<label>Module colors<select id="module-colors"><option value="type">Module type</option>'
               f'<option value="kegg"{kegg_selected}>KEGG enrichment</option>'
               + go_modes + '</select></label>'
               '<label id="kegg-pathway-field" hidden>KEGG pathway<select id="kegg-pathway"></select></label>'
               + go_field)
    marker_fill = 'ctx.fillStyle = root?colors.outcome:kegg.color(data.nodes[node], colors);'
    replacements = [
        ('<label>Traversal<select', options+'<label>Traversal<select'),
        ("'use strict';", "'use strict';\n"+script),
        ('  const label = id=>data.nodes[id].label;',
         '  const kegg = bindKeggColors(data, $);\n  const label = id=>data.nodes[id].label;'),
        ('ctx.fillStyle = root?colors.outcome:colors[data.nodes[node].kind];', marker_fill),
        ('    for (const [node,[x,y]] of pos) {',
         '    kegg.renderLegend([...pos.keys()].map(i=>data.nodes[i]));\n    for (const [node,[x,y]] of pos) {'),
        ('    const find = data.nodes[selected];',
         '    const find = data.nodes[selected];\n    kegg.showNode(pane,find);'),
        ("  $('node').addEventListener('change',locateNode);",
         "  $('node').addEventListener('change',locateNode);\n  kegg.listen(()=>{draw(); showRoute();});"),
    ]
    if include_go:
        replacements += [
            ('ctx.arc(x,y,root?6:5,0,Math.PI*2);',
             'const outline = kegg.outline(data.nodes[node]);\n'
             '      ctx.arc(x,y,(root||outline)?6:5,0,Math.PI*2);'),
            ("      ctx.fill();\n      ctx.fillStyle = '#213543';",
             '      ctx.fill();\n'
             '      if (outline) {\n'
             '        ctx.save(); ctx.setLineDash([]); ctx.lineWidth = 2; ctx.strokeStyle = outline;\n'
             '        ctx.stroke(); ctx.restore();\n'
             '      }\n'
             "      ctx.fillStyle = '#213543';"),
        ]
    for old,new in replacements:
        if template.count(old)!=1:
            raise ValueError('Could not attach enrichment colors to this network template.')
        template = template.replace(old,new,1)
    return template


def matching_go_annotation(directory, manifest, kegg):
    if annotation := manifest.get('go_enrichment'):
        return read_block(directory, annotation)
    # Older ROSMAP viewers can share the frozen annotation for the same feature roster.
    representation = {'L4': 'global', 'region': 'regional'}.get(kegg['scope'])
    if representation is None:
        return None
    source = directory.parent/f'paper1_rosmap_expanded_pathology_{representation}'
    registry = source/'manifest.json'
    if not registry.is_file():
        return None
    annotation = json.loads(registry.read_text(encoding='utf-8')).get('go_enrichment')
    if not annotation:
        return None
    go = read_block(source, annotation)
    if go['scope'] == kegg['scope'] and set(go['eligible']) == set(kegg['eligible']):
        return go
    return None


@st.cache_data(show_spinner=False,max_entries=2)
def build_document(directory: Path, manifest: dict, target: dict) -> str:
    data = read_block(directory,manifest['common'])
    template = prepare_opening_view((directory/manifest['viewer']).read_text(encoding='utf-8'))
    if manifest['slug'] in WHOLE_MODULE_VIEWERS:
        data['moduleComposition'] = rosmap_composition()
        data['moduleEnrichment'] = load_regional_enrichment('rosmap')
        template = prepare_module_composition(template)
    if variant := target.get('active_variant'):
        data.update(read_block(directory, variant['data']))
        template = prepare_visuals(template)
        from module_correlations import prepare_correlations

        template = prepare_correlations(template)
    else:
        data.update(read_block(directory,target['outcome']))
        needed = set(target['upstream_groups'])
        data['upstreamEdges'] = {}
        for key in target['upstream_blocks']:
            block = read_block(directory,manifest['upstream'][key])
            data['upstreamEdges'].update((group,edges) for group,edges in block.items() if group in needed)
        visuals = manifest.get('outcome_visuals')
        if visuals:
            data['outcomeHeatmaps'] = read_block(directory,visuals['heatmaps'][target['id']])
            cohorts = set(target['upstream_blocks'])
            data['edgeCorrelations'] = {k:v for k,v in read_block(directory,visuals['edge_correlations']).items()
                                        if k in cohorts}
            template = prepare_visuals(template)
    if annotation := manifest.get('kegg_enrichment'):
        data['kegg'] = read_block(directory, annotation)
        if go := matching_go_annotation(directory, manifest, data['kegg']):
            data['go'] = go
        template = prepare_kegg_colors(template, include_go='go' in data)
    if correlation := manifest.get('module_correlations'):
        from module_correlations import load_payload, prepare_correlations

        data['moduleCorrelations'] = load_payload(directory, correlation, [m['model'] for m in data['models']],
                                                  read_block)
        template = prepare_correlations(template)
    raw = json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode()
    packed = base64.b64encode(gzip.compress(raw,compresslevel=3,mtime=0)).decode()
    return template.replace('%%AGGREGATE_DATA%%',packed)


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
    if variants := target.get('variants'):
        requested_inputs = st.query_params.get('inputs', 'all__raw_pc1')
        default_input = next((i for i, item in enumerate(variants) if item['id'] == requested_inputs), 0)
        indexed = {item['label']: item for item in variants}
        with st.sidebar:
            selection = st.selectbox('Network inputs', list(indexed), index=default_input,
                                     key=manifest['slug']+'_inputs')
        variant = indexed[selection]
        target = {**target, 'active_variant': variant}
        st.caption(f"{target['n_models']:,} configurations for {outcome} across {len(variants)} input variants. "
                   f"The selected variant contains {variant['n_models']} configurations.")
        payload = read_block(directory, variant['data'])
        summaries = [{'model_id': model['model'], **model['summary']} for model in payload['models']]
        result = io.StringIO()
        fields = list(dict.fromkeys(field for row in summaries for field in row))
        writer = csv.DictWriter(result, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(summaries)
        st.download_button('Download configuration summaries (TSV)', result.getvalue(),
                           file_name=f"{manifest['slug']}_{target['id']}_{variant['id']}.tsv",
                           mime='text/tab-separated-values')
    else:
        st.caption(f"{target['n_models']:,} network configurations for {outcome}.")
    with st.spinner('Loading the network explorer…'):
        height = 1480 if 'outcome_visuals' in manifest or 'active_variant' in target else 1180
        if manifest.get('module_correlations') or 'active_variant' in target:
            height += 1160
        components.html(build_document(directory,manifest,target),height=height,scrolling=True)
