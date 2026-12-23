function showModuleComposition(pane, node, counts, enrichment) {
  if (!['CT','TS'].includes(node.kind)) return;
  const id = node.id.match(/^(?:(?:CT|TS):)?(M\d+)(?::global)?$/i)?.[1];
  const regions = Object.entries(counts[id] || {});
  const total = regions.reduce((n,[,value])=>n+value, 0);
  if (!total) return;
  const panel = document.createElement('section');
  panel.className = 'module-composition';
  panel.setAttribute('aria-label','Module composition by region');
  const title = document.createElement('h4');
  title.textContent = 'Module composition by region';
  const summary = document.createElement('p');
  summary.className = 'secondary';
  summary.textContent = `${total.toLocaleString()} gene–region features`;
  panel.append(title,summary);
  for (const [name, count] of regions) {
    const line = document.createElement('div');
    line.className = 'module-composition-row';
    const region = document.createElement('span');
    region.textContent = name;
    const bar = document.createElement('meter');
    bar.min=0;
    bar.max=total;
    bar.value=count;
    bar.setAttribute('aria-label',`${name} share of module`);
    const value = document.createElement('span');
    value.textContent = `${count.toLocaleString()} · ${((100*count)/total).toFixed(1)}%`;
    line.append(region,bar,value);
    panel.append(line);
  }
  if (enrichment) showRegionalEnrichment(panel,id,enrichment);
  pane.append(panel);
}
