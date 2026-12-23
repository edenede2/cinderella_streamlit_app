function bindKeggColors(data, $) {
  const mode = $('module-colors');
  const muted = '#99a4af';
  const missing = '#4d5359';
  const libraries = [];

  function library(key, name, input, field, topLabel, defaultGroup, palette, highlight) {
    const {eligible, hits, note, q_max, scope, terms} = data[key];
    const eligibleNodes = new Set(eligible);
    const select = $(input);
    const aspect = key==='go' ? $('go-aspect') : null;
    const aspectMatches = index => !aspect || aspect.value==='all' || terms[index][2]===aspect.value;
    const termGroup = term => term[2] || defaultGroup;
    const categories = [...new Set(terms.map(termGroup))].sort();
    const categoryColors = new Map(categories.map((category,i)=>[category,palette[i % palette.length]]));
    const threshold = `q < ${q_max}`;
    const options = terms.map(([id,label],i)=>[i,label || id,id])
                         .sort((a,b)=>a[1].localeCompare(b[1])||a[2].localeCompare(b[2]));
    function showOptions(query = '') {
      const previous = select.value;
      const list = document.createDocumentFragment();
      list.append(new Option(topLabel,'top'));
      for (const [i,label,id] of options) {
        if (aspectMatches(i) && `${label} ${id}`.toLowerCase().includes(query)) {
          list.append(new Option(`${label} · ${id.replace('KEGG_','')}`,String(i)));
        }
      }
      select.replaceChildren(list);
      select.value = previous;
      if (select.selectedIndex < 0) select.value = 'top';
    }
    showOptions();

    function lookup(node) {
      if (!['CT','TS'].includes(node.kind)) return null;
      const nodeKey = scope==='region' ? node.id : node.id.match(/^(?:(?:CT|TS):)?(M\d+)(?::|$)/)?.[1];
      if (!eligibleNodes.has(nodeKey)) return {text:`No ${name} annotation`,color:missing};
      const entries = hits[nodeKey] || [];
      if (select.value==='top') {
        const top = entries.find(([index])=>aspectMatches(index));
        if (!top) return {text:`No enrichment at ${threshold}`,color:muted};
        const [i,q,overlap] = top;
        const category = termGroup(terms[i]);
        return {text:category,color:categoryColors.get(category),name:terms[i][1],q,overlap};
      }
      const i = Number(select.value);
      const term = terms[i][1] || terms[i][0];
      const hit = entries.find(entry=>entry[0]===i);
      return hit ? {text:`Enriched at ${threshold}`,color:highlight,name:term,q:hit[1],overlap:hit[2]}
                 : {text:`Does not meet ${threshold}`,color:muted,name:term};
    }

    const legend = document.createElement('div');
    legend.className = 'legend secondary';
    legend.setAttribute('aria-label',`${name} colors`);
    legend.hidden = true;
    return {key,name,field,select,scope,note,legend,lookup,showOptions};
  }

  libraries.push(library('kegg','KEGG','kegg-pathway','kegg-pathway-field','Top pathway category','Other KEGG',
                         ['#007f73','#965020','#ad2762','#5550a2','#345f23','#365d9b','#846000','#824b80'], '#007f73'));
  if (data.go) libraries.push(library('go','GO','go-term','go-term-field','Aspect of top GO term','Other GO',
                                      ['#9f3619','#225487','#6d328a'], '#6d328a'));
  const [kegg,go] = libraries;
  const combined = () => mode.value==='kegg-go';
  const enabled = item => mode.value===item.key || combined();
  const clinical = document.createElement('div');
  clinical.className = 'legend secondary';
  clinical.setAttribute('aria-label','Other node colors');
  clinical.hidden = true;
  $('legend').after(...libraries.map(item=>item.legend),clinical);

  function swatch(legend, label, color, ring) {
    const item = document.createElement('span');
    const mark = document.createElement('i');
    mark.className = 'swatch';
    if (ring) mark.style.border = `2px solid ${color}`;
    else mark.style.background = color;
    item.append(mark,label);
    legend.append(item);
  }

  const clinicalTypes = new Map([
    ['outcome',['Outcome','#b43149']],['cell',['Cell signature','#8d518b']],
    ['pathology',['Pathology','#985618']],['demographics',['Demographics and study','#556879']]
  ]);

  function renderLegend(visibleNodes) {
    $('legend').hidden = mode.value!=='type';
    clinical.hidden = mode.value==='type';
    if (go) {
      $('go-aspect-field').hidden = !enabled(go);
      $('go-search-field').hidden = !enabled(go);
    }
    for (const item of libraries) {
      const active = enabled(item);
      $(item.field).hidden = !active;
      item.legend.hidden = !active;
      if (!active) continue;
      item.legend.replaceChildren();
      const ring = combined() && item.key==='go';
      const title = document.createElement('strong');
      title.textContent = combined() ? `${item.name} ${ring?'outline':'fill'}` : item.name;
      item.legend.append(title);
      const colors = new Map();
      for (const node of visibleNodes) {
        const entry = item.lookup(node);
        if (entry) colors.set(entry.text,entry.color);
      }
      for (const [label,color] of colors) swatch(item.legend,label,color,ring);
      const help = document.createElement('div');
      help.style.flexBasis = '100%';
      help.textContent = item.note;
      item.legend.append(help);
    }
    if (clinical.hidden) return;
    clinical.replaceChildren();
    const present = new Set(visibleNodes.map(node=>node.kind));
    for (const [type,[label,color]] of clinicalTypes) {
      if (present.has(type)) swatch(clinical,label,color,false);
    }
  }

  function showNode(pane,node) {
    for (const item of libraries) {
      if (!enabled(item)) continue;
      const entry = item.lookup(node);
      if (!entry) continue;
      const details = document.createElement('p');
      details.className = 'secondary';
      details.dataset.enrichment = item.key;
      details.textContent = entry.q===undefined
        ? [item.name,entry.name,entry.text].filter(Boolean).join(' · ')
        : `${entry.name || entry.text} · ${item.name} q = ${entry.q.toPrecision(3)} · ${entry.overlap} overlapping ${item.scope==='region'?'genes':'gene–region items'}`;
      pane.append(details);
    }
  }

  return {
    color(node, typeColors) {
      const source = mode.value==='go' ? go : enabled(kegg) ? kegg : null;
      return source?.lookup(node)?.color || typeColors[node.kind];
    },
    outline(node) {
      return combined() ? go?.lookup(node)?.color : undefined;
    },
    renderLegend,
    showNode,
    listen(redraw) {
      mode.addEventListener('change',redraw);
      for (const item of libraries) item.select.addEventListener('change',redraw);
      if (go) {
        const search = $('go-term-filter');
        function applyGoFilters() {
          go.showOptions(search.value.trim().toLowerCase());
          redraw();
        }
        search.addEventListener('input',applyGoFilters);
        $('go-aspect').addEventListener('change',applyGoFilters);
      }
    }
  };
}
