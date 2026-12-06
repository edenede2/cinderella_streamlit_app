function bindKeggColors(data, $) {
  const {eligible, hits, note, q_max, scope, terms} = data.kegg;
  const eligibleNodes = new Set(eligible);
  const palette = ['#007f73', '#965020', '#ad2762', '#5550a2', '#345f23', '#365d9b', '#846000', '#824b80'];
  const categories = [...new Set(terms.map(term=>term[2] || 'Other KEGG'))].sort();
  const categoryColors = new Map(categories.map((term,i)=>[term,palette[i % palette.length]]));
  const muted = '#99a4af';
  const missing = '#4d5359';
  const mode = $('module-colors');
  const pathway = $('kegg-pathway');
  const threshold = `q < ${q_max}`;
  const sorted = terms.map(([id,name],i)=>[i,name || id,id])
                      .sort((a,b)=>a[1].localeCompare(b[1])||a[2].localeCompare(b[2]));
  pathway.add(new Option('Top pathway category','top'));
  for (const [i,name,id] of sorted) pathway.add(new Option(`${name} · ${id.replace('KEGG_','')}`,String(i)));

  function moduleKey(node) {
    if (!['CT','TS'].includes(node.kind)) return null;
    if (scope==='region') return node.id;
    return node.id.match(/^(?:(?:CT|TS):)?(M\d+)(?::|$)/)?.[1] || null;
  }

  function lookup(node) {
    const key = moduleKey(node);
    if (key===null) return null;
    if (!eligibleNodes.has(key)) return {text:'No KEGG annotation',color:missing};
    const entries = hits[key] || [];
    if (pathway.value==='top') {
      if (!entries.length) return {text:`No pathway at ${threshold}`,color:muted};
      const [index,q,overlap] = entries[0];
      const [,name,rawCategory] = terms[index];
      const category = rawCategory || 'Other KEGG';
      return {text:category,color:categoryColors.get(category),name,q,overlap};
    }
    const i = Number(pathway.value);
    const entry = entries.find(item=>item[0]===i);
    const name = terms[i][1] || terms[i][0];
    return entry
      ? {text:`Enriched at ${threshold}`,color:'#007f73',name,q:entry[1],overlap:entry[2]}
      : {text:`Does not meet ${threshold}`,color:muted,name};
  }

  const legend = document.createElement('div');
  legend.className = 'legend secondary';
  legend.setAttribute('aria-label','KEGG colors');
  legend.hidden = true;
  $('legend').after(legend);

  function renderLegend(visibleNodes) {
    const enabled = mode.value==='kegg';
    $('kegg-pathway-field').hidden = !enabled;
    $('legend').hidden = enabled;
    legend.hidden = !enabled;
    if (!enabled) return;
    legend.replaceChildren();
    const clinical = new Map([
      ['outcome',['Outcome','#b43149']],['cell',['Cell signature','#8d518b']],
      ['pathology',['Pathology','#985618']],['demographics',['Demographics and study','#556879']]
    ]);
    const colors = new Map();
    for (const node of visibleNodes) {
      const entry = lookup(node);
      if (entry) colors.set(entry.text,entry.color);
      else if (clinical.has(node.kind)) colors.set(...clinical.get(node.kind));
    }
    for (const [label,color] of colors) {
      const item = document.createElement('span');
      const swatch = document.createElement('i');
      swatch.className = 'swatch';
      swatch.style.background = color;
      item.append(swatch,label);
      legend.append(item);
    }
    const help = document.createElement('div');
    help.style.flexBasis = '100%';
    help.textContent = note;
    legend.append(help);
  }

  function showNode(pane,node) {
    if (mode.value!=='kegg') return;
    const entry = lookup(node);
    if (!entry) return;
    const details = document.createElement('p');
    details.className = 'secondary';
    details.textContent = entry.q===undefined
      ? [entry.name,entry.text].filter(Boolean).join(' · ')
      : `${entry.name || entry.text} · KEGG q = ${entry.q.toPrecision(3)} · ${entry.overlap} overlapping ${scope==='region'?'genes':'gene–region items'}`;
    pane.append(details);
  }

  return {
    color(node, typeColors) {
      return (mode.value==='kegg' ? lookup(node)?.color : null) || typeColors[node.kind];
    },
    renderLegend,
    showNode,
    listen(redraw) {
      mode.addEventListener('change',redraw);
      pathway.addEventListener('change',redraw);
    }
  };
}
