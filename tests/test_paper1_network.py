"""Verify directed depth, thresholds and the archived N3 interface."""

from pathlib import Path
import unittest

import pandas as pd
from streamlit.testing.v1 import AppTest

from paper1_network_view import directed_view


ROOT = Path(__file__).resolve().parents[1]
LABEL = "Paper 1 · ROSMAP Bayesian networks"


class DirectedViewTest(unittest.TestCase):
    def test_threshold_precedes_hops(self):
        edges = pd.DataFrame(
            [("outcome", "child", 1), ("disconnected", "child", 1),
             ("cell", "module", .8), ("module", "outcome", .3),
             ("another", "outcome", .7), ("another", "module", .6)],
            columns=["source","target","inclusion"],
        )
        distance, shown = directed_view(edges, "outcome", 1)
        self.assertEqual(distance, {"outcome":0, "module":1, "another":1})
        self.assertEqual(len(shown),2)
        distance, shown = directed_view(edges, "outcome", 2)
        self.assertEqual(distance["cell"],2)
        self.assertEqual(len(shown),4)
        distance, shown = directed_view(edges, "outcome", 2, minimum=.4)
        self.assertEqual(distance, {"outcome":0, "another":1})
        self.assertEqual(len(shown),1)
        distance, shown = directed_view(edges, "outcome", 0)
        self.assertEqual(distance, {"outcome":0})
        self.assertTrue(shown.empty)

    def test_missing_bootstrap_value_does_not_pass_threshold(self):
        edges = pd.DataFrame(
            [("a", "target", .7, .2), ("b", "a", .8, None)],
            columns=["source","target","inclusion","bootstrap_frequency"],
        )
        distance, _ = directed_view(edges, "target", 2, metric="bootstrap_frequency",minimum=.1)
        self.assertEqual(distance, {"target":0,"a":1})


class Paper1AppTest(unittest.TestCase):
    def test_published_n3_path_changes(self):
        at = AppTest.from_file(str(ROOT/"app.py"),default_timeout=25).run()
        self.assertFalse(at.exception)
        self.assertIn("Module-level",[x.value for x in at.radio])
        results = next(w for w in at.selectbox if w.label=="Results folder")
        at = results.select(LABEL).run()
        self.assertFalse(at.exception)
        self.assertEqual(len(at.get("plotly_chart")),1)
        configuration = next(w for w in at.selectbox if w.label=="Configuration")
        models = pd.read_csv(ROOT/"data/datasets/paper1_rosmap_bn/models.tsv",sep="\t")
        n3b = models.loc[models.label.eq(configuration.options[1]),"model_id"].item()
        configuration.select(n3b).run()
        self.assertFalse(at.exception)
        depth = next(w for w in at.slider if w.label=="Distance to target (hops)")
        depth.set_value(1).run()
        self.assertFalse(at.exception)
        data = at.dataframe[0].value
        self.assertEqual(set(data.Source), {"Amyloid","M1548 · AC","M1757 · PCG"})
        self.assertTrue(data.Hops.eq(1).all())
        next(w for w in at.slider if w.label=="Distance to target (hops)").set_value(2).run()
        self.assertFalse(at.exception)
        data = at.dataframe[0].value
        self.assertEqual(set(data.loc[data.Hops.eq(2),"Source"]),
                         {"Astrocytes · AC · nonoverlap","Microglia · PCG · nonoverlap"})
