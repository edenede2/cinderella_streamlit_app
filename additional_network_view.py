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


ASSETS = Path(__file__).resolve().parent / 'assets'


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


def prepare_kegg_colors(template):
    script = (ASSETS/'kegg_network_colors.js').read_text(encoding='utf-8')
    options = ('<label>Module colors<select id="module-colors">'
               '<option value="type">Module type</option><option value="kegg">KEGG enrichment</option>'
               '</select></label>'
               '<label id="kegg-pathway-field" hidden>KEGG pathway<select id="kegg-pathway"></select></label>')
    replacements = [
        ('<label>Traversal<select', options+'<label>Traversal<select'),
        ("'use strict';", "'use strict';\n"+script),
        ('  const label = id=>data.nodes[id].label;',
         '  const kegg = bindKeggColors(data, $);\n  const label = id=>data.nodes[id].label;'),
        ('ctx.fillStyle = root?colors.outcome:colors[data.nodes[node].kind];',
         'ctx.fillStyle = root?colors.outcome:kegg.color(data.nodes[node], colors);'),
        ('    for (const [node,[x,y]] of pos) {',
         '    kegg.renderLegend([...pos.keys()].map(i=>data.nodes[i]));\n    for (const [node,[x,y]] of pos) {'),
        ('    const find = data.nodes[selected];',
         '    const find = data.nodes[selected];\n    kegg.showNode(pane,find);'),
        ("  $('node').addEventListener('change',locateNode);",
         "  $('node').addEventListener('change',locateNode);\n  kegg.listen(()=>{draw(); showRoute();});"),
    ]
    for old,new in replacements:
        if template.count(old)!=1:
            raise ValueError('Could not attach KEGG colors to this network template.')
        template = template.replace(old,new,1)
    return template


@st.cache_data(show_spinner=False,max_entries=2)
def build_document(directory: Path, manifest: dict, target: dict) -> str:
    data = read_block(directory,manifest['common'])
    data.update(read_block(directory,target['outcome']))
    needed = set(target['upstream_groups'])
    data['upstreamEdges'] = {}
    for key in target['upstream_blocks']:
        block = read_block(directory,manifest['upstream'][key])
        data['upstreamEdges'].update((group,edges) for group,edges in block.items() if group in needed)
    template = (directory/manifest['viewer']).read_text(encoding='utf-8')
    visuals = manifest.get('outcome_visuals')
    if visuals:
        data['outcomeHeatmaps'] = read_block(directory,visuals['heatmaps'][target['id']])
        cohorts = set(target['upstream_blocks'])
        data['edgeCorrelations'] = {k:v for k,v in read_block(directory,visuals['edge_correlations']).items()
                                    if k in cohorts}
        template = prepare_visuals(template)
    if annotation := manifest.get('kegg_enrichment'):
        data['kegg'] = read_block(directory, annotation)
        template = prepare_kegg_colors(template)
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
    st.caption(f"{target['n_models']:,} network configurations for {outcome}.")
    with st.spinner('Loading the network explorer…'):
        height = 1480 if 'outcome_visuals' in manifest else 1180
        if manifest.get('module_correlations'):
            height += 1160
        components.html(build_document(directory,manifest,target),height=height,scrolling=True)
