"""Render the correlation matrix for the active Explorer candidate roster."""
import base64
import gzip
import json
from pathlib import Path

import streamlit as st
import streamlit.components.v1 as components

ASSETS = Path(__file__).resolve().parent / "assets"


def assets():
    return (
        (ASSETS / "module_correlations.html").read_text(encoding="utf-8"),
        (ASSETS / "module_correlations.js").read_text(encoding="utf-8"),
    )


def load_payload(directory, spec, model_ids, read_block):
    index = read_block(directory, spec["index"])
    models = {model: index["models"][model] for model in model_ids if model in index["models"]}
    contexts = {key: read_block(directory, spec["contexts"][key])
                for key in sorted({entry[0] for entry in models.values()})}
    rosters = {key: index["rosters"][key] for key in sorted({entry[1] for entry in models.values()})}
    names = {node: index["names"][node]
             for node in {name for roster in rosters.values() for name in roster}
             | {name for block in contexts.values() for name in block["phenotypes"]}}
    return dict(names=names, models=models, rosters=rosters, contexts=contexts)


def prepare_correlations(template):
    markup, script = assets()
    replacements = [
        ("</main>", markup + "</main>"),
        ("'use strict';", "'use strict';\n" + script),
        ("  const data = await new Response(unpacked).json();",
         "  const data = await new Response(unpacked).json();\n"
         "  const moduleCorrelations = bindModuleCorrelations(data.moduleCorrelations);"),
        ("    current = candidates[0];",
         "    current = candidates[0];\n    moduleCorrelations.setModel(current.model);"),
    ]
    for previous, updated in replacements:
        if template.count(previous) != 1:
            raise ValueError("Could not attach screened score correlations to the network viewer.")
        template = template.replace(previous, updated, 1)
    return template


@st.cache_data(show_spinner=False, max_entries=8)
def standalone_document(directory, spec, model_ids):
    from additional_network_view import read_block

    payload = load_payload(directory, spec, model_ids, read_block)
    if not payload["models"]:
        return None
    markup, script = assets()
    raw = json.dumps([payload, model_ids], ensure_ascii=False, separators=(",", ":")).encode()
    packed = base64.b64encode(gzip.compress(raw, mtime=0)).decode()
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width"></head>
<body style="margin:0">{markup}
<script id="matrix-input" type="application/octet-stream">{packed}</script>
<script>
{script}
(async function() {{
 const bytes=Uint8Array.from(atob(document.getElementById('matrix-input').textContent),c=>c.charCodeAt(0));
 const decoded=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
 const [data,ids]=await new Response(decoded).json();
 bindModuleCorrelations(data).setModels(ids);
}})();
</script></body></html>"""


def show_correlations(directory, manifest, model_ids):
    if (spec := manifest.get("module_correlations")) and model_ids:
        document = standalone_document(directory, spec, tuple(model_ids))
        if document:
            components.html(document, height=1100, scrolling=True)
