"""Paper 1 graph explorer for outcome parent sets and locally fitted upstream links."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from html import escape
import re
from textwrap import wrap

import networkx as nx
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from module_composition import rosmap_composition, show_composition, whole_module_id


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
DEMOGRAPHIC_LABELS = {
    "Demo:age":"Age at baseline", "Demo:sex":"Sex", "Demo:education":"Education (years)",
    "Demo:study":"Study (ROS / MAP)",
}
REGIONS = {"AC","DLPFC","PCG"}
STYLES = {
    "Target": ("#1E2747","diamond",24),
    "Demographic / study": ("#325F96","triangle-up",19),
    "Pathology": ("#B45A35","square",17),
    "Cell signature": ("#745894","hexagon",19),
    "Module": ("#1C7776","circle",17),
    "Focused module": ("#91591B","circle",21),
}


def node_label(node: str) -> str:
    if node in OUTCOMES:
        return OUTCOMES[node]
    if node in DEMOGRAPHIC_LABELS:
        return DEMOGRAPHIC_LABELS[node]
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
    return parts[-1] if parts[0] in {"CT","TS"} else parts[0]


def node_kind(node, target):
    if node == target:
        return "Target"
    if node in DEMOGRAPHIC_LABELS:
        return "Demographic / study"
    if node in OUTCOMES:
        return "Pathology"
    if node.startswith(("Cell:", "CellDisjoint:")):
        return "Cell signature"
    return "Module"


SUPPORT_METRICS = {"Bootstrap selection":"bootstrap_frequency", "Inclusion weight":"inclusion"}
MODULE_PATTERN = re.compile(r"^(SR:[^:]+:M\d+|(?:(?:CT|TS):)?M\d+)(?=:|$)")


def module_key(node):
    matched = MODULE_PATTERN.match(node)
    return matched[1].removeprefix("CT:").removeprefix("TS:") if matched else ""


def depth_limit(edges, target):
    graph = nx.from_pandas_edgelist(edges, "source", "target", create_using=nx.DiGraph)
    graph.add_node(target)
    return nx.dag_longest_path_length(graph.subgraph(nx.ancestors(graph, target) | {target}))


@dataclass
class NetworkView:
    distance: dict
    edges: pd.DataFrame
    paths: nx.DiGraph


def directed_view(edges, target, max_hops, thresholds=None, focus=None):
    """Build valid route steps in layers, each with its own support rule.

    A node may occur at several hops. Each retained edge must participate in a
    connected route whose closer steps also pass their corresponding thresholds.
    """
    thresholds = thresholds or {}
    paths = nx.DiGraph()
    destination = (target,0)
    paths.add_node(destination)
    frontier = {target}
    for hop in range(1,max_hops+1):
        candidates = edges.loc[edges.target.isin(frontier)]
        metric, minimum = thresholds.get(hop,("inclusion",0))
        if minimum > 0:
            candidates = candidates.loc[candidates[metric].ge(minimum)]
        paths.add_edges_from(((row.source,hop),(row.target,hop-1))
                             for row in candidates.itertuples(index=False))
        frontier = set(candidates.source)
        if not frontier:
            break

    if focus is not None:
        # Keep complete routes to the outcome, together with upstream routes
        # that actually reach a focused state. An unrelated shortcut cannot enter.
        relevant = nx.DiGraph()
        relevant.add_node(destination)
        for state in [v for v in paths if v[0] in focus]:
            relevant.add_node(state)
            ancestors = nx.ancestors(paths,state) | {state}
            descendants = nx.descendants(paths,state) | {state}
            relevant.add_edges_from(paths.subgraph(ancestors).edges)
            relevant.add_edges_from(paths.subgraph(descendants).edges)
        paths = relevant

    distance = {}
    for node,hop in paths:
        distance[node] = min(hop,distance.get(node,hop))
    hops = defaultdict(set)
    for (source,hop),(receiver,_) in paths.edges:
        hops[source,receiver].add(hop)
    positions = [(row.source,row.target) for row in edges.itertuples(index=False)]
    visible = edges.loc[[position in hops for position in positions]].copy()
    visible["hops"] = [tuple(sorted(hops[row.source,row.target])) for row in visible.itertuples(index=False)]
    return NetworkView(distance,visible,paths)


def pretty_fraction(value):
    if pd.isna(value):
        return "Unavailable"
    if 0 < value < .001:
        return "<0.1%"
    return f"{value:.1%}"


def figure_for(view, target, focus):
    layers = defaultdict(list)
    for node,hop in view.paths:
        layers[hop].append(node)
    coordinates = {
        (node,hop): (-hop,(len(nodes)-1)/2-i)
        for hop,nodes in layers.items()
        for i,node in enumerate(sorted(nodes,key=node_label))
    }
    fig = go.Figure()
    annotations = []
    for kind, selected, color, dash, label in [
        ("outcome",True,"#397470","solid","Selected outcome parent"),
        ("upstream",True,"#8478A1","dot","Selected upstream parent"),
        ("outcome",False,"#90A6A5","dash","Other tested outcome parent"),
        ("upstream",False,"#A499BC","dot","Other tested upstream parent"),
    ]:
        line_x, line_y, mark_x, mark_y, details = [], [], [], [], []
        rows = view.edges.loc[view.edges.kind.eq(kind) & view.edges.selected.eq(selected)]
        for row in rows.itertuples(index=False):
            for hop in row.hops:
                x0,y0 = coordinates[row.source,hop]
                x1,y1 = coordinates[row.target,hop-1]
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
                    f"<br>Hop from outcome: {hop}"
                )
        if line_x:
            fig.add_trace(go.Scatter(x=line_x,y=line_y,mode="lines",name=label,
                                     line={"color":color,"width":1.6,"dash":dash},hoverinfo="skip"))
            fig.add_trace(go.Scatter(x=mark_x,y=mark_y,mode="markers",showlegend=False,
                                     marker={"color":color,"size":10,"opacity":.4},
                                     hovertext=details,hovertemplate="%{hovertext}<extra></extra>"))
    for kind, (color, symbol, size) in STYLES.items():
        states = [(node,hop) for node,hop in coordinates
                  if ("Focused module" if node in focus else node_kind(node,target))==kind]
        if not states:
            continue
        positions = [coordinates[state] for state in states]
        labels = ["<br>".join(wrap(node_label(node),23)) for node,_ in states]
        marker_sizes = [size if len(layers[hop])<=28 else 6 for _,hop in states]
        for (x,y),label,marker_size in zip(positions,labels,marker_sizes):
            if marker_size == size:
                annotations.append(dict(x=x,y=y,text=label,showarrow=False,xanchor="left",
                                        xshift=size/2+4,yshift=0 if kind=="Target" else 16,
                                        bgcolor="rgba(255,255,255,0.92)",borderpad=2,
                                        font={"size":13,"color":"#232C43"},align="left"))
        fig.add_trace(go.Scatter(x=[xy[0] for xy in positions],y=[xy[1] for xy in positions],
                                 mode="markers",text=labels,name=kind,
                                 marker={"color":color,"symbol":symbol,"size":marker_sizes,
                                         "line":{"color":"#ffffff","width":1}},
                                 customdata=[list(state) for state in states],
                                 hovertemplate="%{text}<br>Node: %{customdata[0]}"
                                               "<br>Distance: %{customdata[1]}<extra></extra>"))
    spread = max(1, max(map(len,layers.values())))
    fig.update_layout(
        template="plotly_white", height=max(420,min(1100,220+60*spread)),
        margin=dict(l=25,r=20,t=20,b=65), annotations=annotations,
        xaxis=dict(range=[-max(layers)-.35,1.2], showgrid=True, zeroline=False,
                   tickmode="array", tickvals=[-n for n in sorted(layers)],
                   ticktext=["Target" if n==0 else f"{n} hop{'s' if n!=1 else ''}" for n in sorted(layers)]),
        yaxis=dict(visible=False,range=[-spread/2-.25,spread/2+.25]), hovermode="closest",
        legend=dict(orientation="h",yanchor="top",y=-.12), dragmode="pan",
    )
    return fig


def combine_evidence(archived, candidates, mode):
    if mode == "Archived display":
        return archived
    extra = candidates if mode == "All tested" else candidates.loc[candidates.selected]
    extra = extra.drop(columns="evidence_id")
    return pd.concat([archived,extra],ignore_index=True).drop_duplicates(["source","target"])


def edge_table(edges):
    return edges.assign(
        Source=edges.source.map(node_label), Target=edges.target.map(node_label),
        Inclusion=edges.inclusion.map(pretty_fraction),
        Bootstrap=edges.bootstrap_frequency.map(pretty_fraction),
        Selected=edges.selected.map({True:"Yes",False:"No"}),
    )


def inspect_module(view, choices, outcome_rows, upstream):
    st.subheader("Selected module")
    focus_set = set(choices)
    reached = focus_set & view.distance.keys()
    if reached:
        for node in sorted(reached):
            state = (node,view.distance[node])
            shortest = nx.shortest_path(view.paths,state,(outcome_rows.target.iloc[0],0))
            st.write(" → ".join(node_label(link) for link,_ in shortest))
    else:
        st.info("No route from this score reaches the outcome with the current settings.")
    direct = outcome_rows.loc[outcome_rows.source.isin(choices)]
    if not direct.empty:
        st.caption("Direct links tested in this configuration, before display filters.")
        st.dataframe(edge_table(direct)[["Source","Inclusion","Bootstrap","Selected"]],
                     use_container_width=True,hide_index=True)
    incoming = upstream.loc[upstream.target.isin(choices)].copy()
    st.markdown("**Candidate parents tested for the module**")
    if incoming.empty:
        st.info("No upstream fit was saved for this score in this configuration.")
        return
    st.caption("These are the saved local fits, including candidates that were not selected or shown.")
    shown = set(view.edges[["source","target"]].itertuples(index=False,name=None))
    incoming["Shown"] = ["Yes" if (row.source,row.target) in shown else "No"
                         for row in incoming.itertuples(index=False)]
    incoming = incoming.sort_values(["target","selected","inclusion"],ascending=[True,False,False])
    st.dataframe(
        edge_table(incoming)[["Source","Target","Inclusion","Bootstrap","Selected","Shown"]],
        use_container_width=True,hide_index=True,
    )


def compare_module_across_outcomes(focus, edges, models):
    tested = edges.loc[edges.kind.eq("outcome") & edges.source.map(module_key).eq(focus)]
    details = tested.merge(models[["model_id","family","label","n"]],on="model_id",validate="many_to_one")
    details = details.sort_values(["target","selected","inclusion"],ascending=[True,False,False])
    table = edge_table(details).rename(columns={
        "Target":"Outcome","Source":"Score","family":"Analysis","label":"Configuration","n":"Donors",
    })
    with st.expander("Compare this module across outcomes"):
        st.caption("Includes every configuration that tested this score as an outcome parent. "
                   "Selection refers to the best-fitting parent set in that particular configuration.")
        st.dataframe(table[["Outcome","Score","Analysis","Configuration","Donors","Selected",
                            "Inclusion","Bootstrap"]],use_container_width=True,hide_index=True)


def show_joint_paths(saved, view, choices):
    if saved.empty:
        return
    saved = saved.assign(nodes=saved.route.str.split(";"))
    if choices:
        saved = saved.loc[saved.nodes.map(lambda nodes: bool(choices.intersection(nodes)))]
    if saved.empty:
        return
    display = []
    for row in saved.sort_values("joint_MAP_frequency",ascending=False).itertuples(index=False):
        states = [(node,row.length-i) for i,node in enumerate(row.nodes)]
        is_visible = all(view.paths.has_edge(*pair) for pair in zip(states,states[1:]))
        display.append({
            "Path": " → ".join(map(node_label,row.nodes)),
            "Hops":row.length,
            "Selected together":f"{round(row.joint_MAP_frequency*row.bootstrap_draws)} of {row.bootstrap_draws}",
            "Shown":"Yes" if is_visible else "No",
        })
    with st.expander("Bootstrap support for paths"):
        st.caption("Each row was present in the best-fitting ordered graph on the full sample. "
                   "Support counts resamples in which all arrows on that path were selected together. "
                   "The rates describe this model with its specified ordering.")
        st.dataframe(pd.DataFrame(display),use_container_width=True,hide_index=True)


def run_paper1_view(manifest, load_tsv, directory=None):
    model_catalog = load_tsv(manifest["models"])
    edges = load_tsv(manifest["edges"])
    upstream = load_tsv(manifest["upstream"])
    st.title("Paper 1 · ROSMAP Bayesian networks")
    controls = st.columns(2)
    outcome = controls[0].selectbox("Outcome", [o for o in OUTCOMES if model_catalog.target.eq(o).any()],
                                    format_func=OUTCOMES.__getitem__)
    models = model_catalog.loc[model_catalog.target.eq(outcome)]
    outcome_edges = edges.loc[edges.model_id.isin(models.model_id) & edges.kind.eq("outcome")].copy()
    outcome_edges["module"] = outcome_edges.source.map(module_key)
    module_options = sorted(set(outcome_edges.module)-{""},key=lambda key:(key.startswith("SR:"),key))
    focus = controls[1].selectbox("Focus on a module", ["",*module_options],
                                   format_func=lambda key: node_label(key) if key else "All modules",
                                   key=f"p1_focus_{outcome}")
    if focus:
        matches = outcome_edges.loc[outcome_edges.module.eq(focus)]
        support = matches.groupby("model_id").selected.any()
        models = models.loc[models.model_id.isin(support.index)].copy()
        models["contains_selected"] = models.model_id.map(support)
        models = models.sort_values("contains_selected",ascending=False,kind="stable")
    selector = st.columns(2)
    family = selector[0].selectbox("Analysis",models.family.unique(),key=f"p1_family_{outcome}_{focus}")
    models = models.loc[models.family.eq(family)].set_index("model_id")
    labels = models.label.to_dict()
    if focus:
        labels = {key:f"{label} · {'selected parent' if support[key] else 'tested candidate'}"
                  for key,label in labels.items()}
    model_id = selector[1].selectbox("Configuration",models.index,format_func=labels.__getitem__,
                                     key=f"p1_configuration_{outcome}_{focus}_{family}")
    model = models.loc[model_id]
    archived = edges.loc[edges.model_id.eq(model_id)]
    direct = archived.loc[archived.kind.eq("outcome")]
    candidates = upstream.loc[upstream.evidence_id.eq(model.upstream_id)]
    choices = set()
    if focus:
        alternate = direct.loc[direct.source.map(module_key).eq(focus)].sort_values(
            ["selected","inclusion"],ascending=False)
        if len(alternate)>1:
            option = st.selectbox("Module score",alternate.source,format_func=node_label,
                                  key=f"p1_score_{model_id}_{focus}")
            choices = {option}
        else:
            choices = set(alternate.source)
    score_view = model["view"]
    st.caption(f"{score_view} · {model.pathology} · {model.quality} · {model.cell_mode} · "
               f"{model.n:,} donors · up to {model.cap} direct parents")
    st.caption(model.upstream_note)
    if score_view.startswith('Global PC1') or score_view == 'CT':
        node_ids = set(archived.source) | set(archived.target) | set(candidates.source) | set(candidates.target)
        modules = {whole_module_id(node) for node in node_ids}
        counts = rosmap_composition()
        show_composition({module: counts[module] for module in modules if module in counts},
                         key=f'p1_composition_{model_id}_{focus}', preferred=focus)

    if not focus:
        a,b = st.columns(2)
        a.metric("Best-set weight",pretty_fraction(model.map_weight))
        b.metric("Exact set recurrence",pretty_fraction(model.recurrence))
        if pd.notna(model.bootstrap_draws):
            st.caption(f"Exact set recurrence uses {int(model.bootstrap_draws)} bootstrap draws.")

    options = st.columns(2)
    show_all = False
    if (~direct.selected).any():
        show_all = options[0].toggle("Include tested outcome candidates",
                                     value=bool(choices and not direct.loc[direct.source.isin(choices),"selected"].any()),
                                     key=f"p1_direct_{model_id}_{focus}")
    local_mode = "Archived display"
    if not candidates.empty:
        local_mode = options[1].selectbox("Upstream links",
                                           ["Archived display","All selected","All tested"],
                                           index=1 if focus else 0,
                                           key=f"p1_upstream_{model_id}_{focus}")
    visible_archive = archived if show_all else archived.loc[archived.kind.ne("outcome") | archived.selected]
    graph_edges = combine_evidence(visible_archive,candidates,local_mode)
    limit = depth_limit(graph_edges,outcome)
    st.caption(f"Longest available route to this outcome: {limit} {'hop' if limit==1 else 'hops'}. "
               "Pathology roots and saved upstream fits set the limit. "
               "Use the upstream menu to check whether this configuration has additional tested connections.")
    depth = 0
    if limit:
        default_depth = min(4 if str(model.upstream_id).startswith("demographics|") else 2,limit)
        depth = st.slider("Distance to target (hops)",0,limit,default_depth,
                          key=f"p1_depth_{model_id}_{focus}_{limit}")
    thresholds = {}
    if depth:
        with st.expander("Edge thresholds by hop",expanded=True):
            st.caption("Hop 1 is the edge into the outcome. Each upstream edge has to pass its own threshold "
                       "and stay connected through the closer hops. A positive threshold excludes unavailable values.")
            columns = st.columns(min(depth,3))
            for hop in range(1,depth+1):
                col = columns[(hop-1)%len(columns)]
                with col:
                    score_type = st.selectbox(f"Hop {hop} support measure",list(SUPPORT_METRICS),
                                              key=f"p1_measure_{model_id}_{focus}_{hop}")
                    support_pct = st.slider(f"Hop {hop} minimum support (%)",0,100,0,
                                            key=f"p1_support_{model_id}_{focus}_{hop}")
                thresholds[hop] = (SUPPORT_METRICS[score_type],support_pct/100)
    view = directed_view(graph_edges,outcome,depth,thresholds,focus=choices if focus else None)
    shown = view.edges.sort_values(["selected","inclusion"],ascending=False)
    if any(count>28 for count in pd.Series([hop for _,hop in view.paths]).value_counts()):
        st.caption("Dense columns use hover labels. Choose a module to isolate its route or use the table to inspect all scores.")
    st.caption(f"{len(view.distance):,} unique nodes · {len(shown):,} unique edges. "
               "A node can appear in more than one column if it participates in routes of different lengths.")
    st.plotly_chart(figure_for(view,outcome,choices),use_container_width=True,
                    config={"displaylogo":False,"scrollZoom":True})
    if not shown.empty:
        table = edge_table(shown)
        table["Hops"] = shown.hops.map(lambda hops:", ".join(map(str,hops)))
        table["Evidence"] = shown.kind.map({"outcome":"Outcome parent fit","upstream":"Separate upstream fit"})
        st.dataframe(table[["Source","Target","Hops","Evidence","Inclusion","Bootstrap","Selected"]],
                     use_container_width=True,hide_index=True)
    elif not focus:
        st.info("No incoming edges meet the current distance and support filters.")
    if focus:
        inspect_module(view,choices,direct,candidates)
        compare_module_across_outcomes(focus,edges,model_catalog)
    if "paths" in manifest and str(model.upstream_id).startswith("demographics|"):
        saved_paths = load_tsv(manifest["paths"])
        show_joint_paths(saved_paths.loc[saved_paths.model_id.eq(model_id)],view,choices)
    with st.expander("Source and interpretation"):
        st.code(model.source,language=None)
        st.write(
            "Inclusion weight sums the BIC weights of candidate parent sets containing an edge. "
            "Bootstrap selection is the fraction of donor resamples in which the edge was in the winning set. "
            "Upstream fits are local to their target node. Paths assemble these local fits under the specified "
            "ordering and describe conditional associations."
        )

    if directory is not None:
        from module_correlations import show_correlations

        show_correlations(directory, manifest, [model_id])
