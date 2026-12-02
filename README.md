# CINDERellA Interactive Results

Streamlit dashboard for exploring CINDERellA module-level and gene-level Bayesian-network outputs.

## Run locally

```bash
pip install -r requirements.txt
streamlit run app.py
```

The app reads the compact snapshot under `data/`. To regenerate that snapshot from the original Eden analysis folders:

```bash
python scripts/prepare_data.py
```

## Included Data

The data snapshot intentionally excludes large MATLAB files, input matrices, PDFs, and PNGs. It includes node maps, edge-frequency files, selection/correlation summaries, driver summaries, and therapeutic target annotations needed for interactive Plotly views.


## Paper 1 ROSMAP Bayesian networks

Choose **Paper 1 · ROSMAP Bayesian networks** under **Results folder**. Select an outcome, analysis and configuration. The dataset includes the N1–N4 figure panels, the regional quality and cell-signature refits, the high-entropy representation comparison and the historical cognition models. It ships aggregate parent-set and edge summaries only. The dataset manifest identifies the source tables and their SHA-256 digests.

**Distance to target** counts directed links toward the selected outcome in the graph that remains after the edge-support filter. At one hop, the chart shows direct outcome parents. At two hops, it adds their upstream parents where saved local fits are available. Solid links lead into the outcome, and dotted links show separate local upstream fits. The figure panels retain their published display rules. Most other configurations let you show other tested direct parents alongside the best set. Edge inclusion weights and bootstrap selection frequencies use different scales of evidence, so the threshold can use either measure. The saved directions follow model constraints and describe conditional associations.

Regenerate this dataset from the local Paper 1 checkout with:

```bash
python scripts/prepare_paper1_bn.py /path/to/inter-tissue-CoExpression
```

The original snapshot generator keeps the Paper 1 entry when its manifest is present.
