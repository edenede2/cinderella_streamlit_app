"""Paper 1 graph explorer for outcome parent sets and locally fitted upstream links."""

from __future__ import annotations

from html import escape
from textwrap import wrap

import networkx as nx
import pandas as pd
import plotly.graph_objects as go
import streamlit as st


OUTCOMES = {
    "cogng_demog_slope": "Demographic-adjusted cognitive decline",
    "cogn_global": "Global cognition",
    "cogng_path_slope": "Pathology-adjusted cognitive decline",
    "amylsqrt_est_8reg": "Amyloid",
    "tangsqrt_est_8reg": "Tangles",
    "gpath": "Global pathology",
}

CELL_LABELS = {
    "ast":"Astrocytes", "mic":"Microglia", "neu":"Neurons",
    "end":"Endothelium", "oli":"Oligodendrocytes", "opc":"Oligodendrocyte precursors",
}
REGIONS = {"AC","DLPFC","PCG"}
STYLES = {
    "Target": ("#1E2747","diamond",24),
    "Pathology": ("#B45A35","square",17),
    "Cell signature": ("#745894","hexagon",19),
    "Module": ("#1C7776","circle",17),
}


def node_label(node: str) -> str:
    if node in OUTCOMES:
        return OUTCOMES[node]
    parts = node.split(":")
    if parts[0] in ("Cell","CellDisjoint"):
        _,region,cell = parts
        suffix = " · nonoverlap" if parts[0] == "CellDisjoint" else ""
        return f"{CELL_LABELS.get(cell,cell)} · {region}{suffix}"
    if parts[0] == "SR":
        return f"{parts[-1]} · {parts[1]} (independent)"
    if len(parts)>1 and parts[-1] in REGIONS:
        suffix = " deviation" if "dev" in parts else ""
        return f"{parts[0]} · {parts[-1]}{suffix}"
    if parts[-1] in {"shared","shared2","shared3"}:
        suffix = {"shared":"shared","shared2":"contrast 1","shared3":"contrast 2"}
        return f"{parts[0]} · {suffix[parts[-1]]}"
    return parts[-1] if parts[0] == "CT" else parts[0]


def node_kind(node, target):
    if node == target:
        return "Target"
    if node in OUTCOMES:
        return "Pathology"
    if node.startswith(("Cell:", "CellDisjoint:")):
        return "Cell signature"
    return "Module"


def directed_view(edges, target, max_hops, metric="inclusion", minimum=0):
    """Limit the thresholded network to directed routes ending at the selected target."""
    eligible = edges if minimum == 0 else edges.loc[edges[metric].ge(minimum)]
    graph = nx.from_pandas_edgelist(eligible, "source", "target", create_using=nx.DiGraph)
    graph.add_node(target)
    distance = dict(nx.single_source_shortest_path_length(graph.reverse(copy=False), target,
                                                         cutoff=max_hops))
    visible = eligible.source.isin(distance) & eligible.target.map(distance).lt(max_hops)
    return distance, eligible.loc[visible].copy()


def pretty_fraction(value):
    if pd.isna(value):
        return "Unavailable"
    if 0 < value < .001:
        return "<0.1%"
    return f"{value:.1%}"


def figure_for(distance, edges, target):
    layers = {}
    for node, depth in distance.items():
        layers.setdefault(depth, []).append(node)
    coordinates = {
        node: (-depth, (len(nodes)-1)/2-i)
        for depth,nodes in layers.items()
        for i,node in enumerate(sorted(nodes,key=node_label))
    }
    fig = go.Figure()
    annotations = []
    for kind, color, dash, label in [
        ("outcome","#397470","solid","Parent of the outcome"),
        ("upstream","#8478A1","dot","Separate upstream fit"),
    ]:
        line_x, line_y, mark_x, mark_y, details = [], [], [], [], []
        for row in edges.loc[edges.kind.eq(kind)].itertuples(index=False):
            x0,y0 = coordinates[row.source]
            x1,y1 = coordinates[row.target]
            line_x.extend([x0,x1,None])
            line_y.extend([y0,y1,None])
            mark_x.append((x0+x1)/2)
            mark_y.append((y0+y1)/2)
            annotations.append(dict(x=x1,y=y1,ax=x1+(x0-x1)*.22,ay=y1+(y0-y1)*.22,
                                    xref="x",yref="y",axref="x",ayref="y",
                                    text="",showarrow=True,arrowhead=2,arrowsize=1.1,
                                    arrowwidth=1.25,arrowcolor=color,standoff=12))
            details.append(
                f"{escape(node_label(row.source))} → {escape(node_label(row.target))}<br>{label}"
                f"<br>Inclusion weight: {escape(pretty_fraction(row.inclusion))}"
                f"<br>Bootstrap selection: {escape(pretty_fraction(row.bootstrap_frequency))}"
            )
        if line_x:
            fig.add_trace(go.Scatter(x=line_x,y=line_y,mode="lines",name=label,
                                     line={"color":color,"width":1.6,"dash":dash},hoverinfo="skip"))
            fig.add_trace(go.Scatter(x=mark_x,y=mark_y,mode="markers",showlegend=False,
                                     marker={"color":color,"size":10,"opacity":.4},
                                     hovertext=details,hovertemplate="%{hovertext}<extra></extra>"))
    for kind, (color, symbol, size) in STYLES.items():
        nodes = [node for node in coordinates if node_kind(node,target)==kind]
        if not nodes:
            continue
        positions = [coordinates[node] for node in nodes]
        labels = ["<br>".join(wrap(node_label(node),23)) for node in nodes]
        for (x,y),label in zip(positions,labels):
            annotations.append(dict(x=x,y=y,text=label,showarrow=False,xanchor="left",
                                    xshift=size/2+4,yshift=0 if kind=="Target" else 16,
                                    bgcolor="rgba(255,255,255,0.92)",borderpad=2,
                                    font={"size":13,"color":"#232C43"},align="left"))
        fig.add_trace(go.Scatter(x=[xy[0] for xy in positions],y=[xy[1] for xy in positions],
                                 mode="markers",text=labels,name=kind,
                                 marker={"color":color,"symbol":symbol,"size":size,
                                         "line":{"color":"#ffffff","width":1}},
                                 customdata=[[node,distance[node]] for node in nodes],
                                 hovertemplate="%{text}<br>Node: %{customdata[0]}"
                                               "<br>Distance: %{customdata[1]}<extra></extra>"))
    spread = max(1, max(map(len,layers.values())))
    fig.update_layout(
        template="plotly_white", height=max(420,min(1100,220+60*spread)),
        margin=dict(l=25,r=20,t=20,b=65), annotations=annotations,
        xaxis=dict(range=[-max(distance.values())-.35,1.2], showgrid=True, zeroline=False,
                   tickmode="array", tickvals=[-n for n in sorted(layers)],
                   ticktext=["Target" if n==0 else f"{n} hop{'s' if n!=1 else ''}" for n in sorted(layers)]),
        yaxis=dict(visible=False,range=[-spread/2-.25,spread/2+.25]), hovermode="closest",
        legend=dict(orientation="h",yanchor="top",y=-.12), dragmode="pan",
    )
    return fig


def run_paper1_view(manifest, load_tsv):
    models = load_tsv(manifest["models"])
    edges = load_tsv(manifest["edges"])
    st.title("Paper 1 · ROSMAP Bayesian networks")
    st.caption("Explore candidate parents of cognition and pathology in the archived analyses.")
    controls = st.columns(3)
    outcome = controls[0].selectbox("Outcome", [o for o in OUTCOMES if models.target.eq(o).any()],
                                    format_func=OUTCOMES.__getitem__)
    models = models.loc[models.target.eq(outcome)]
    family = controls[1].selectbox("Analysis", models.family.unique())
    models = models.loc[models.family.eq(family)].set_index("model_id")
    model_id = controls[2].selectbox("Configuration", models.index,
                                     format_func=lambda key: models.at[key,"label"])
    model = models.loc[model_id]
    model_edges = edges.loc[edges.model_id.eq(model_id)]
    st.caption(
        f"{model.view} · {model.pathology} · {model.quality} · {model.cell_mode} · "
        f"{model.n:,} donors · up to {model.cap} direct parents"
    )
    st.caption(model.upstream_note)
    a,b = st.columns(2)
    a.metric("Best-set weight", pretty_fraction(model.map_weight))
    b.metric("Exact set recurrence", pretty_fraction(model.recurrence))
    if pd.notna(model.bootstrap_draws):
        st.caption(f"Exact set recurrence uses {int(model.bootstrap_draws)} bootstrap draws.")
    if model_edges.loc[model_edges.kind.eq("outcome"),"selected"].eq(False).any():
        show_all = st.toggle("Include other tested outcome parents",value=False)
    else:
        show_all = False
    if not show_all:
        model_edges = model_edges.loc[model_edges.selected]
    distances, _ = directed_view(model_edges, outcome, None)
    max_distance = max(distances.values())
    current_depth = min(2,max_distance)
    sliders = st.columns(3)
    if max_distance:
        current_depth = sliders[0].slider("Distance to target (hops)",0,max_distance,current_depth,
                                           key=f"p1_depth_{model_id}_{show_all}")
    metric_names = {"Inclusion weight": "inclusion","Bootstrap selection": "bootstrap_frequency"}
    metric = sliders[1].selectbox("Filter by",list(metric_names))
    support = sliders[2].slider("Minimum edge support (%)",0,100,0)
    if support and model_edges[metric_names[metric]].isna().any():
        st.caption("Edges with unavailable support for the selected measure are hidden at this threshold.")
    distances, shown = directed_view(model_edges,outcome,current_depth,metric_names[metric],support/100)
    st.caption(
        f"{len(distances):,} nodes · {len(shown):,} edges. Distance is measured along the arrows toward the outcome "
        "after applying the edge filter. Upstream links are conditional model fits. The arrow directions follow "
        "the model structure."
    )
    st.plotly_chart(figure_for(distances,shown,outcome),use_container_width=True,
                    config={"displaylogo":False,"scrollZoom":True})
    if shown.empty:
        st.info("No incoming edges meet the current distance and support filters.")
    else:
        table = shown.assign(
            Source=shown.source.map(node_label), Target=shown.target.map(node_label),
            Evidence=shown.kind.map({"outcome":"Outcome parent fit","upstream":"Separate upstream fit"}),
            Hops=shown.target.map(distances)+1, Selected=shown.selected,
            Inclusion=shown.inclusion.map(pretty_fraction),
            Bootstrap=shown.bootstrap_frequency.map(pretty_fraction),
        )
        st.dataframe(table[["Source","Target","Hops","Evidence","Inclusion","Bootstrap","Selected"]],
                     use_container_width=True,hide_index=True)
    with st.expander("Source and interpretation"):
        st.code(model.source,language=None)
        st.write(
            "Inclusion weight sums the BIC weights of candidate parent sets containing the edge. "
            "Bootstrap selection counts how often an edge was in the winning set after resampling donors. "
            "Upstream fits are local to their target node, and can use a different candidate set."
        )
