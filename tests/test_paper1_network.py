"""Verify directed route filters, module focus and archived N3 parity."""

from pathlib import Path
import unittest

import pandas as pd
from streamlit.testing.v1 import AppTest

from paper1_network_view import depth_limit, directed_view


ROOT = Path(__file__).resolve().parents[1]
LABEL = "Paper 1 · ROSMAP Bayesian networks"


class DirectedViewTest(unittest.TestCase):
    def setUp(self):
        self.edges = pd.DataFrame(
            [("outside", "child", .99, .99),
             ("pathology", "cell", .8, .8), ("cell", "module", .9, .11),
             ("module", "outcome", .3, .3), ("other", "outcome", .7, .7),
             ("other", "module", .6, .6), ("module", "other", .2, .2)],
            columns=["source","target","inclusion","bootstrap_frequency"],
        )

    def test_thresholds_follow_connected_hops(self):
        only_direct = directed_view(self.edges,"outcome",1)
        self.assertEqual(only_direct.distance,{"outcome":0,"module":1,"other":1})
        self.assertEqual(len(only_direct.edges),2)
        two = directed_view(self.edges,"outcome",2,{1:("inclusion",.4),2:("inclusion",.1)})
        self.assertEqual(two.distance,{"outcome":0,"other":1,"module":2})
        self.assertEqual(two.edges.hops.tolist(),[(1,),(2,)])
        self.assertEqual(directed_view(self.edges,"outcome",0).distance,{"outcome":0})

    def test_focus_keeps_routes_through_the_module(self):
        edges = self.edges.loc[~self.edges.source.eq("other") | self.edges.target.ne("module")]
        view = directed_view(edges,"outcome",3,{
            1:("bootstrap_frequency",.25),2:("inclusion",.75),3:("bootstrap_frequency",.7)
        },focus={"module"})
        self.assertEqual(view.distance,{"outcome":0,"module":1,"cell":2,"pathology":3})
        self.assertEqual(set(view.edges.source),{"module","cell","pathology"})
        self.assertEqual(depth_limit(edges,"outcome"),4)
        strict = directed_view(edges,"outcome",3,{2:("bootstrap_frequency",.7)},focus={"module"})
        self.assertNotIn("cell",strict.distance)
        self.assertNotIn("pathology",strict.distance)
        self.assertIn("module",strict.distance)

    def test_same_edge_can_participate_at_more_than_one_hop(self):
        edges = self.edges.loc[~self.edges.source.eq("other") | self.edges.target.ne("module")]
        view = directed_view(edges,"outcome",3,focus={"module"})
        cell_edge = view.edges.loc[view.edges.source.eq("cell")]
        self.assertEqual(cell_edge.hops.item(),(2,3))
        self.assertEqual(view.edges.loc[view.edges.source.eq("other"),"hops"].item(),(1,))

    def test_missing_bootstrap_value_does_not_pass_positive_threshold(self):
        edges = pd.DataFrame(
            [("a","target",.7,.2),("b","a",.8,None)],
            columns=["source","target","inclusion","bootstrap_frequency"],
        )
        view = directed_view(edges,"target",2,{2:("bootstrap_frequency",.1)})
        self.assertEqual(view.distance,{"target":0,"a":1})


def widget(app, kind, label):
    return next(item for item in getattr(app,kind) if item.label==label)


class Paper1AppTest(unittest.TestCase):
    def open_paper1(self):
        app = AppTest.from_file(str(ROOT/"app.py"),default_timeout=25).run()
        self.assertFalse(app.exception)
        self.assertIn("Module-level",[x.value for x in app.radio])
        return widget(app,"selectbox","Results folder").select(LABEL).run()

    def test_original_n3_panel_and_hop_specific_threshold(self):
        app = self.open_paper1()
        config = widget(app,"selectbox","Configuration")
        models = pd.read_csv(ROOT/"data/datasets/paper1_rosmap_bn/models.tsv",sep="\t")
        n3b = models.loc[models.label.eq(config.options[1]),"model_id"].item()
        config.select(n3b).run()
        self.assertFalse(app.exception)
        widget(app,"slider","Distance to target (hops)").set_value(1).run()
        self.assertEqual(set(app.dataframe[0].value.Source),{"Amyloid","M1548 · AC","M1757 · PCG"})
        self.assertTrue(app.dataframe[0].value.Hops.eq("1").all())
        widget(app,"slider","Distance to target (hops)").set_value(2).run()
        self.assertEqual(set(app.dataframe[0].value.loc[lambda table:table.Hops.eq("2"),"Source"]),
                         {"Astrocytes · AC · nonoverlap","Microglia · PCG · nonoverlap"})
        widget(app,"slider","Hop 2 minimum support (%)").set_value(97).run()
        self.assertFalse(app.exception)
        self.assertEqual(set(app.dataframe[0].value.loc[lambda table:table.Hops.eq("2"),"Source"]),
                         {"Astrocytes · AC · nonoverlap"})
        self.assertEqual(len(app.dataframe[0].value.loc[lambda table:table.Hops.eq("1")]),3)

    def test_m1572_and_m1543_show_routes_and_saved_upstream_evidence(self):
        app = self.open_paper1()
        for key in ["M1572","M1543"]:
            widget(app,"selectbox","Focus on a module").select(key).run()
            self.assertFalse(app.exception)
            self.assertTrue(any(f"{key} · PCG → Demographic-adjusted cognitive decline" in m.value
                                for m in app.markdown))
            upstream = app.dataframe[-2].value
            self.assertIn("Outcome",app.dataframe[-1].value.columns)
            self.assertIn("Amyloid",set(upstream.Source))
            self.assertIn("Tangles",set(upstream.Source))
            self.assertTrue(upstream.loc[upstream.Source.isin(["Amyloid","Tangles"]),"Selected"].eq("No").all())
            self.assertTrue(upstream.Target.eq(f"{key} · PCG").all())

    def test_expanded_evidence_exposes_real_three_hop_graph(self):
        app = self.open_paper1()
        config = widget(app,"selectbox","Configuration")
        models = pd.read_csv(ROOT/"data/datasets/paper1_rosmap_bn/models.tsv",sep="\t")
        n3b = models.loc[models.label.eq(config.options[1]),"model_id"].item()
        config.select(n3b).run()
        widget(app,"selectbox","Upstream links").select("All tested").run()
        self.assertFalse(app.exception)
        self.assertEqual(widget(app,"slider","Distance to target (hops)").max,3)
        widget(app,"slider","Distance to target (hops)").set_value(3).run()
        data = app.dataframe[0].value
        self.assertTrue(data.Hops.str.contains("3").any())

    def test_both_full_pc1_panels_available_for_decline(self):
        app = self.open_paper1()
        for label,size in [("Global PC1 · all 125 CT modules",125),
                           ("Global PC1 · all 153 eligible modules (CT and TS)",153)]:
            widget(app,"selectbox","Analysis").select(label).run()
            self.assertFalse(app.exception)
            widget(app,"toggle","Include tested outcome candidates").set_value(True).run()
            table = app.dataframe[0].value
            self.assertEqual(sum(table.Source.str.fullmatch(r"M[0-9]+")),size)
        widget(app,"selectbox","Focus on a module").select("M660").run()
        self.assertFalse(app.exception)
        comparison = app.dataframe[-1].value
        self.assertIn("Global PC1 · all 125 CT modules",set(comparison.Analysis))
        self.assertIn("Demographic-adjusted cognitive decline",set(comparison.Outcome))

    def test_demographics_cells_and_pathology_network(self):
        app = self.open_paper1()
        widget(app,"selectbox","Analysis").select("Demographics · regional cells · amyloid and tangles").run()
        self.assertFalse(app.exception)
        direct = app.dataframe[0].value
        self.assertEqual(set(direct.loc[direct.Hops.eq("1"),"Source"]),
                         {"Age at baseline","Tangles","M1918"})
        self.assertTrue(direct.Source.str.startswith("Astrocytes").any())
        paths = app.dataframe[1].value
        joint = paths.loc[paths.Path.str.contains("Age at baseline → Tangles"),"Selected together"]
        self.assertEqual(joint.item(),"50 of 100")
        widget(app,"selectbox","Upstream links").select("All tested").run()
        self.assertEqual(widget(app,"slider","Distance to target (hops)").max,4)
        self.assertFalse(app.exception)
