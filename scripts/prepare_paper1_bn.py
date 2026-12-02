"""Package aggregate Paper 1 Bayesian analysis tables for CINDERellA Explorer."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import networkx as nx
import pandas as pd


APP_ROOT = Path(__file__).resolve().parents[1]
SLUG = "paper1_rosmap_bn"
LABEL = "Paper 1 · ROSMAP Bayesian networks"
MANIFEST = f"datasets/{SLUG}/manifest.json"
QUALITY = "20261129_regional_bn_quality_figures/tables"
ENTROPY = "20261129_high_entropy_ct_networks/tables"
HISTORICAL = "20261122_sfn_integrated/tables"
ALL_CT = "20261202_all_ct_global_pc1_decline/tables"
DEMO_RESULT = "20261202_layered_demographics_decline/tables"
LAYERED_DEMO = "Demographics · regional cells · amyloid and tangles"
FULL_PANEL = "Global PC1 · all 125 CT modules"
FULL_JOINT_PANEL = "Global PC1 · all 153 eligible modules (CT and TS)"
FIGURES = "Published figures (N1–N4)"
REGIONAL = "Regional PC1 · quality and cell signatures"
HIGH_ENTROPY = "High-entropy CT · representation comparison"
HISTORICAL_COGNITION = "Historical CT and independent regional models"

EDGE_COLS = ["model_id", "source", "target", "kind", "inclusion", "bootstrap_frequency", "selected"]
CANDIDATE_FIELDS = ["view", "key", "condition", "target", "cell_mode", "coverage"]


def paper1_index_entry(data_root: Path) -> list[dict]:
    if not (data_root / MANIFEST).is_file():
        return []
    return [dict(slug=SLUG, label=LABEL, manifest=MANIFEST, kind="paper1_bn")]


def upstream_details(model):
    if model.target.startswith("cog"):
        return "Upstream A/T are separate local fits with the same quality and cell settings."
    return "This fit treats pathology as the outcome. Upstream pathway overlays are unavailable."


def upstream_id(model):
    if not model.target.startswith("cog"):
        return ""
    if model.family in (REGIONAL, FIGURES) and model.view.startswith("Three disjoint"):
        return f"regional|{model.quality}|{model.cell_mode}"
    if model.family in (FIGURES, HIGH_ENTROPY) and model.pathology != "No pathology candidates":
        return f"entropy|{model.view}|{model.cell_mode}"
    return ""


def pack_upstream(regional, entropy):
    """Store each local upstream analysis once, with no fabricated bootstrap frequencies."""
    tables = []
    for name, frame, fields in [
        ("regional", regional, ["quality", "cell_mode"]),
        ("entropy", entropy, ["view", "cell_mode"]),
    ]:
        data = frame.rename(columns={"parent":"source","MAP":"selected","MAP_frequency":"bootstrap_frequency"}).copy()
        data["kind"] = "upstream"
        data["evidence_id"] = name+"|"+data[fields[0]]+"|"+data[fields[1]]
        tables.append(data.reindex(columns=["evidence_id",*EDGE_COLS[1:]]))
    return pd.concat(tables, ignore_index=True)


def export(project: Path, app: Path) -> dict:
    sources = {}

    def read(folder, name):
        relative = f"paper1/{folder}/{name}.tsv"
        path = project / relative
        sources[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
        return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=["NA"],
                           low_memory=False)

    models, edges = [], []

    def add(family, target, label, view, pathology, quality, cells, n, cap, map_weight,
            recurrence, draws, upstream_note, source, observed_set):
        model_id = f"p1_{len(models)+1:03}"
        models.append(dict(model_id=model_id, family=family, target=target, label=label,
                           view=view, pathology=pathology, quality=quality, cell_mode=cells,
                           n=int(n), cap=int(cap), map_weight=map_weight, recurrence=recurrence,
                           bootstrap_draws=draws, upstream_note=upstream_note, source=source,
                           observed_set=observed_set))
        return model_id

    def edge(model_id, source, target, kind, inclusion, frequency, selected):
        edges.append((model_id, source, target, kind, inclusion, frequency, selected))

    def add_direct(model_id, model_target, candidates):
        for row in candidates.itertuples(index=False):
            edge(model_id, row.node, model_target, "outcome", row.inclusion, row.MAP_frequency, row.MAP)

    def add_upstream(model_id, outcome_candidates, candidates):
        # Source fits concern the selected outcome parents and their locally fitted ancestors.
        # The graph distinguishes these from the directly fitted arrows into the outcome.
        graph = nx.DiGraph()
        selected = candidates.loc[candidates.MAP]
        graph.add_edges_from(zip(selected.target, selected.parent))
        reachable = set(outcome_candidates)
        for node in outcome_candidates:
            if node in graph:
                reachable.update(nx.descendants(graph, node))
        for row in selected[selected.target.isin(reachable)].itertuples(index=False):
            edge(model_id, row.parent, row.target, "upstream", row.inclusion,
                 getattr(row, "MAP_frequency", None), True)

    panels = read(QUALITY, "figure_panels")
    figure_edges = read(QUALITY, "figure_edges")
    for row in panels.itertuples(index=False):
        figure_id = row.figure.split("_", 1)[0]
        source = f"paper1/{QUALITY}/figure_edges.tsv"
        results = figure_edges.loc[figure_edges.figure.eq(row.figure) & figure_edges.panel.eq(row.panel)]
        id_ = add(FIGURES, row.target, f"{figure_id} {row.panel}", row.view,
                  "Amyloid and tangles eligible" if row.target.startswith("cog") else "Pathology as outcome",
                  row.quality, row.cell_mode, row.n, 3, row.MAP_weight, row.exact_MAP_recurrence, 100,
                  "Archived panel. Upstream arrows follow the figure display rule (selected in at least 40% of bootstraps).",
                  source, row.MAP)
        for link in results.itertuples(index=False):
            edge(id_, link.source, link.target, link.kind, link.inclusion, link.frequency, True)

    by_quality = read(QUALITY, "refit_models")
    q_keys = ["quality", "cell_mode"]
    q_nodes = read(QUALITY, "refit_nodes").groupby(q_keys + ["target"], sort=False)
    q_links = read(QUALITY, "ordered_upstream_links").groupby(q_keys, sort=False)
    for row in by_quality.itertuples(index=False):
        key = (row.quality, row.cell_mode)
        id_ = add(REGIONAL, row.target, " · ".join(key), "Three disjoint regional PC1s",
                  "Amyloid and tangles eligible" if row.target.startswith("cog") else "Pathology as outcome",
                  *key, row.n, 3, row.MAP_weight, row.exact_MAP_recurrence, row.bootstrap_draws,
                  upstream_details(row), f"paper1/{QUALITY}/refit_models.tsv", row.MAP)
        add_direct(id_, row.target, q_nodes.get_group((*key, row.target)))
        if row.target.startswith("cog"):
            add_upstream(id_, row.MAP.split(";") if row.MAP else [], q_links.get_group(key))

    high_models = read(ENTROPY, "network_models")
    high_nodes = read(ENTROPY, "network_nodes")
    high_bootstrap = read(ENTROPY, "network_bootstrap_nodes")
    high_exact_sets = read(ENTROPY, "network_bootstrap_exact_sets").set_index(["target","view","cell_mode"])
    high_links = read(ENTROPY, "layered_upstream_edges").groupby(["view","cell_mode"], sort=False)
    boot_keys = ["target", "view", "cell_mode", "node"]
    eligible = high_nodes.key.eq("Matched") & (
        high_nodes.condition.eq("AT") | ~high_nodes.target.str.startswith("cog")
    )
    supported = high_nodes.loc[eligible].merge(
        high_bootstrap[boot_keys+["MAP_frequency"]], on=boot_keys, how="left", validate="many_to_one"
    )
    high_nodes = pd.concat([supported, high_nodes.loc[~eligible]], ignore_index=True)
    high_groups = high_nodes.groupby(CANDIDATE_FIELDS, sort=False)
    path_names = {"AT":"Amyloid and tangles eligible", "A":"Amyloid eligible",
                  "T":"Tangles eligible", "G":"Global pathology eligible", "None":"No pathology candidates"}
    for row in high_models.itertuples(index=False):
        key = tuple(getattr(row, field) for field in CANDIDATE_FIELDS)
        bootstrap_key = (row.target, row.view, row.cell_mode)
        cogn = row.target.startswith("cog")
        has_boot = (row.key == "Matched" and (row.condition == "AT" or not cogn)
                    and bootstrap_key in high_exact_sets.index)
        local_key = (row.view, row.cell_mode)
        has_upstream = (cogn and row.condition != "None" and local_key in high_links.groups)
        pathology = path_names[row.condition] if cogn else "Pathology as outcome"
        note = (
            "Separate local upstream fits considered amyloid, tangles and global pathology. "
            "An upstream pathology may therefore differ from the outcome candidates."
            if has_upstream else "Upstream links are unavailable for this outcome configuration."
        )
        id_ = add(HIGH_ENTROPY, row.target,
                  f"{row.view} · {pathology} · {row.cell_mode} · {row.coverage}", row.view,
                  pathology, "Original", row.cell_mode, row.n, row.cap, row.MAP_weight,
                  high_exact_sets.loc[bootstrap_key,"exact_MAP_recurrence"] if has_boot else None,
                  high_exact_sets.loc[bootstrap_key,"bootstrap_draws"] if has_boot else None,
                  note, f"paper1/{ENTROPY}/network_models.tsv", row.MAP)
        add_direct(id_, row.target, high_groups.get_group(key))
        if has_upstream:
            add_upstream(id_, row.MAP.split(";") if row.MAP else [], high_links.get_group(local_key))

    legacy_models = read(HISTORICAL, "cognitive_driver_model_fits")
    legacy_nodes = read(HISTORICAL, "cognitive_driver_all_candidates")
    legacy_groups = legacy_nodes.loc[legacy_nodes.main_screen.astype(str).eq("True")].groupby(
        ["model","outcome"], sort=False)
    core_at = "20261122_sfn_integrated/data/at"
    core_rank = "20261122_sfn_integrated/data/rank"
    pathology_names = {"gpath", "amylsqrt_est_8reg", "tangsqrt_est_8reg"}
    keys = ["model","outcome","node"]
    original_path = read(core_at, "observed_all_candidate_inclusion")
    original_path = original_path[original_path.node.isin(pathology_names) & original_path.observed_in_panel]
    path_boot = read(core_at, "all_candidate_bootstrap_summary")[keys+["MAP_parent_frequency"]]
    path_rows = original_path.merge(path_boot, on=keys, validate="one_to_one").rename(
        columns={"observed_selection_weighted_inclusion":"inclusion"})
    conditioned = read(core_at, "capacity_matched_node_inclusion")
    conditioned = conditioned[conditioned.node.isin(pathology_names) & conditioned.evaluated_in_experiment].copy()
    conditioned["model"] = "Capacity_" + conditioned.model
    conditioned = conditioned.rename(columns={"observed_capacity2_inclusion":"inclusion"})
    rank_summary = read(core_rank, "exact_cognitive_model_summary_ABC").set_index(["condition","arm"])
    rank_boot = read("20261118_rank_sensitivity/tables", "cognitive_bootstrap_summary_ABC")
    rank_paths = rank_boot[rank_boot.node.isin(pathology_names)].set_index(["condition","arm","node"])
    weight_map = read(core_at, "all_model_manifest").set_index(["key","outcome"]).MAP_set_weight.to_dict()
    capacity_map = read(core_at, "capacity_matched_model_summary").set_index(["model","outcome"]).conditional_MAP_weight
    weight_map.update({("Capacity_"+m,o): val for (m,o),val in capacity_map.items()})
    grouped_path_rows = pd.concat([path_rows, conditioned], ignore_index=True).groupby(["model","outcome"])
    legacy_paths = {**path_names, "gpath":"Global pathology eligible",
                    "amylsqrt_est_8reg":"Amyloid eligible", "tangsqrt_est_8reg":"Tangles eligible",
                    "Historical":"No pathology candidates"}
    for row in legacy_models.itertuples(index=False):
        candidates = legacy_groups.get_group((row.model, row.outcome))
        index_key = row.configuration
        winning = set(row.winning_set.split(";"))
        group = (row.model, row.outcome)
        pathology_edges = []
        map_weight = weight_map.get(group)
        if row.family == "Single pathology":
            rank_key = (f"{index_key}__{row.outcome}",row.model.rsplit("_",1)[1])
            summary = rank_summary.loc[rank_key]
            map_weight = summary.MAP_set_weight
            pathology_edges.append((index_key, summary.pathology_inclusion,
                                    rank_paths.loc[(*rank_key,index_key),"unconditional_MAP_frequency"]))
        elif group in grouped_path_rows.groups:
            pathology_edges.extend(grouped_path_rows.get_group(group)[
                ["node","inclusion","MAP_parent_frequency"]].itertuples(index=False,name=None))
        id_ = add(HISTORICAL_COGNITION, row.outcome, f"{row.model} · {row.representation}",
                  row.representation, legacy_paths.get(index_key,index_key), "Original", "No cell signatures",
                  row.n, row.cap, map_weight, row.whole_set_recurrence, int(candidates.bootstrap_draws.max()),
                  "Exact local outcome parent sets only. Upstream full-graph chains did not converge.",
                  f"paper1/{HISTORICAL}/cognitive_driver_model_fits.tsv", row.winning_set)
        for link in candidates.itertuples(index=False):
            edge(id_, link.node, row.outcome, "outcome", link.main_weight,
                 link.bootstrap_MAP_frequency, str(link.main_MAP)=="True")
        for node, inclusion, frequency in pathology_edges:
            edge(id_, node, row.outcome, "outcome", inclusion, frequency, node in winning)

    all_ct_models = read(ALL_CT, "network_models")
    all_ct_nodes = read(ALL_CT, "network_nodes").groupby(["panel","condition"],sort=False)
    for row in all_ct_models.itertuples(index=False):
        pathology = "Amyloid and tangles eligible" if row.condition=="AT" else "No pathology candidates"
        family = FULL_PANEL if row.panel=="CT" else FULL_JOINT_PANEL
        id_ = add(family,row.target,pathology,f"Global PC1 · {row.n_modules} candidates ({row.panel})",
                  pathology,"Archived scores and matched donor set","No cell signatures",
                  row.n,row.cap,row.MAP_weight,row.exact_MAP_recurrence,row.bootstrap_draws,
                  f"Exact outcome-parent fit with all {row.n_modules} eligible {row.panel} scores and no screening. "
                  "The fit supplies direct outcome links only.",
                  f"paper1/{ALL_CT}/network_models.tsv",row.MAP)
        add_direct(id_,row.target,all_ct_nodes.get_group((row.panel,row.condition)))

    layered = read(DEMO_RESULT, "network_models")
    layered_edges = read(DEMO_RESULT, "network_edges")
    if layered_edges.target.str.startswith("Demo:").any():
        raise ValueError("Demographic and study nodes must be roots")
    roots_per_fit = layered_edges.loc[layered_edges.source.str.startswith("Demo:")].groupby("key").source.nunique()
    if not layered.set_index("key").n_demographic.eq(roots_per_fit).all():
        raise ValueError("Demographic roots do not match the model manifest")
    layered_routes = read(DEMO_RESULT, "network_paths")
    demo_model_ids = {}
    for row in layered.itertuples(index=False):
        id_ = add(LAYERED_DEMO,row.target,f"{row.view} · {row.cell_mode}",row.view,
                  "Amyloid and tangles eligible","Baseline age, sex, education and study as roots",
                  row.cell_mode,row.n,row.cap,row.MAP_weight,row.exact_MAP_recurrence,row.bootstrap_draws,
                  "Demographic and study nodes have only outgoing arrows. They may feed pathology, "
                  "cell signatures, modules or decline. The regional signatures summarize bulk expression.",
                  f"paper1/{DEMO_RESULT}/network_models.tsv",row.MAP)
        demo_model_ids[row.key] = id_
        details = layered_edges.loc[layered_edges.key.eq(row.key)]
        directly = details.loc[details.target.eq(row.target)].rename(columns={"source":"node"})
        add_direct(id_,row.target,directly)
        upstream_rows = details.loc[details.target.ne(row.target)].rename(columns={"source":"parent"})
        add_upstream(id_,row.MAP.split(";") if row.MAP else [],upstream_rows)
    demo_upstream = layered_edges.loc[layered_edges.target_type.ne("outcome")].copy()
    demo_upstream["evidence_id"] = "demographics|"+demo_upstream.key.map(demo_model_ids)
    demo_upstream["kind"] = "upstream"
    demo_upstream = demo_upstream.rename(columns={"MAP":"selected","MAP_frequency":"bootstrap_frequency"})
    demo_paths = layered_routes.assign(model_id=layered_routes.key.map(demo_model_ids))[
        ["model_id","route","length","joint_MAP_frequency","bootstrap_draws"]]
    if demo_paths.model_id.isna().any() or not demo_paths.joint_MAP_frequency.between(0,1).all():
        raise ValueError("Invalid demographic path recurrence")
    model_table = pd.DataFrame(models)
    edge_table = pd.DataFrame(edges, columns=EDGE_COLS)
    upstream_columns = ["evidence_id",*EDGE_COLS[1:]]
    upstream = pd.concat([pack_upstream(q_links.obj,high_links.obj),demo_upstream[upstream_columns]],
                         ignore_index=True)
    evidence_ids = set(upstream.evidence_id)
    model_table["upstream_id"] = [
        "demographics|"+model.model_id if model.family==LAYERED_DEMO else upstream_id(model)
        for model in model_table.itertuples(index=False)
    ]
    model_table.loc[~model_table.upstream_id.isin(evidence_ids),"upstream_id"] = ""
    checked = validate(model_table, edge_table)
    if upstream.duplicated(["evidence_id","source","target"]).any():
        raise ValueError("Duplicate upstream evidence")
    for column in ["inclusion","bootstrap_frequency"]:
        values = upstream[column]
        if not values.dropna().between(-1e-12,1+1e-12).all():
            raise ValueError(f"Invalid upstream {column} range")
        upstream[column] = values.clip(0,1)
    for _, candidates in upstream.groupby("evidence_id"):
        graph = nx.from_pandas_edgelist(candidates,"source","target",create_using=nx.DiGraph)
        if not nx.is_directed_acyclic_graph(graph):
            raise ValueError("An upstream evidence set contains a cycle")
    data = app / "data"
    dest = data / "datasets" / SLUG
    dest.mkdir(parents=True, exist_ok=True)
    model_table.to_csv(dest/"models.tsv", sep="\t", index=False, lineterminator="\n")
    for filename, table in [("edges.tsv.gz",edge_table),("upstream.tsv.gz",upstream)]:
        table.to_csv(dest/filename,sep="\t",index=False,lineterminator="\n",
                     compression={"method":"gzip","mtime":0})
    demo_paths.to_csv(dest/"paths.tsv",sep="\t",index=False,lineterminator="\n")
    manifest = dict(slug=SLUG, label=LABEL, models=f"datasets/{SLUG}/models.tsv",
                    edges=f"datasets/{SLUG}/edges.tsv.gz", upstream=f"datasets/{SLUG}/upstream.tsv.gz",
                    paths=f"datasets/{SLUG}/paths.tsv",
                    n_upstream_evidence=len(upstream), source_checksums=sources, **checked)
    (data/MANIFEST).write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
    path = data / "index.json"
    index = json.loads(path.read_text(encoding="utf-8"))
    index["datasets"] = [item for item in index["datasets"] if item["slug"]!=SLUG] + paper1_index_entry(data)
    path.write_text(json.dumps(index, indent=2)+"\n", encoding="utf-8")
    return manifest


def validate(models, edges):
    if (models.model_id.duplicated().any() or models.duplicated(["target","family","label"]).any()
            or edges.duplicated(["model_id","source","target"]).any()):
        raise ValueError("Duplicate model or edge in Paper 1 snapshot")
    if set(edges.model_id) != set(models.model_id):
        raise ValueError("Missing or unexpected model edges")
    for field in ["inclusion","bootstrap_frequency"]:
        values = pd.to_numeric(edges[field])
        if not values.dropna().between(-1e-12,1+1e-12).all():
            raise ValueError(f"Invalid {field} range: {values.min()} to {values.max()}")
        edges[field] = values.clip(0,1)
    groups = edges.groupby("model_id",sort=False)
    for model in models.itertuples(index=False):
        selected = groups.get_group(model.model_id)
        selected = selected[selected.selected]
        observed = selected.loc[selected.kind.eq("outcome")]
        if (set(observed.source) != set(model.observed_set.split(";"))- {""}
                or not observed.target.eq(model.target).all()):
            raise ValueError(f"Snapshot disagrees with archived parent set: {model.label}")
        graph = nx.from_pandas_edgelist(selected, "source", "target", create_using=nx.DiGraph)
        if not nx.is_directed_acyclic_graph(graph):
            raise ValueError(f"Selected overlay contains a cycle: {model.label}")
        graph.add_node(model.target)
        if nx.ancestors(graph,model.target) | {model.target} != set(graph):
            raise ValueError(f"Disconnected selected parents in {model.label}")
    return dict(n_models=len(models), n_edges=len(edges))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path, help="Local inter-tissue-CoExpression checkout")
    args = parser.parse_args()
    summary = export(args.project.resolve(), APP_ROOT)
    print(f"Packaged {summary['n_models']} configurations and {summary['n_edges']} edges.")
