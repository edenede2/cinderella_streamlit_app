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

### Focus on a module and inspect upstream support

**Focus on a module** lists scores tested for the selected outcome. Configurations that selected that module as a direct parent appear first. Choose the specific regional component where the model offers more than one score. The graph keeps the routes involving the chosen score. The parent table includes all saved pathology and cell candidates for that score, with separate flags for selection in the archived fit and visibility under the current graph filters.

**Upstream links** switches from the archived display to all selected links or every tested local link. The maximum distance is the longest directed route recorded in the selected graph. The expanded evidence can expose a three-hop path from pathology through a cell signature and a module to a cognitive outcome. Some fits saved only the outcome's own candidate parents. The explorer uses those fits as recorded.

**Edge thresholds by hop** starts at the outcome. Hop 1 controls links into it, hop 2 controls links into the preceding nodes, and so on. Each hop has its own measure and minimum. An edge can appear at more than one hop if it lies on several surviving routes. The plot draws a node in each applicable column, and the edge table lists every qualifying hop for each distinct edge.

### Full CT panel for demographic-adjusted decline

Under **Demographic-adjusted cognitive decline**, select **Global PC1 · all 125 CT modules**. This analysis keeps every eligible archived CT PC1 in competition on the same 415 donors, with a cap of three direct parents. The two configurations differ in whether amyloid and tangles are eligible. The model uses the same rank-normal transform and paired 500 donor draws as the previous E2 comparison, with the full panel fixed in every draw. **Global PC1 · all 153 eligible modules (CT and TS)** adds the 28 tissue-specific modules from the same discovery partition. Turn on **Include tested outcome candidates** to display every tested module edge.

With a module selected, **Compare this module across outcomes** lists the configurations that tested the module for any outcome, with selection status and support.

### Demographic, regional cell-signature and pathology nodes

Under **Demographic-adjusted cognitive decline**, select **Demographics · regional cells · amyloid and tangles**. All four configurations use the same 276 matched donors and include age at baseline, sex, education and ROS/MAP study as roots. Amyloid and tangles can feed the regional cell signatures and the modules. AC, DLPFC and PCG each contribute six bulk expression signatures. The global and regional module options use a cap of three parents per node. The regional sensitivity uses marker signatures with overlaps removed.

The default graph follows the parents selected in the fitted configuration. **Include tested outcome candidates** and **Upstream links** show alternatives. **Bootstrap support for paths** counts donor resamples where all the edges in a saved full-sample path were selected together. These are directed statistical models under a predefined order.

### Additional results · 2026-12-02

Choose **Additional results · 2026-12-02** in **Results folder**. The page opens on the unadjusted cognitive slope (`slope_ref`). Use the explorer to change the donor set, module representation and included node groups, or to view the full undirected component and the fitted directions and joint bootstrap support for a selected route.

The dataset is packaged from the verified aggregate-only standalone explorer:

```bash
python scripts/prepare_additional_networks.py /path/to/standalone_network_explorer.html
```

The manifest records the source hash, counts and checksums of compressed data blocks. The package contains aggregate configuration and edge data. The original input phenotypes and donor-level expression stay in the analysis project.

### Additional results · Validation · 2026-12-02

Choose **Additional results · Validation · 2026-12-02** in **Results folder** for the 5,448 networks fitted in donors with incomplete tissue coverage. The **Outcome** and **Validation panel** controls cover 12 outcomes and six tissue-coverage panels. The page opens on unadjusted cognitive decline in the DLPFC+PCG-only panel. The validation networks use discovery-fitted module and cell-score loadings projected onto measured regions. The discovery results remain available under **Additional results · 2026-12-02**.

Package the verified aggregate validation explorer for deployment with:

```bash
python scripts/prepare_additional_networks.py /path/to/Additional_Results_Validation_Explorer.html --validation
```

The two **Additional results** explorers show paired heatmaps for the current outcome and model below the graph. Correlations are marginal Pearson r on rank-normal scores on the displayed donor sample. Frequencies count direct-edge selection across the bootstrap draws. The edge-label control shows the same pairwise r values for the links in the graph, and both the graph and the heatmaps can be exported as PNG.

To rebuild the visual data after packaging the networks, run `python scripts/prepare_outcome_visuals.py /path/to/aggregate/tables` and add `--validation` for the incomplete-region validation tables.
