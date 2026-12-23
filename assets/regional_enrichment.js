const regionalEnrichmentState = {library:'go', mode:'regional', query:'', open:false};

function showRegionalEnrichment(pane, module, data) {
  if (!data.libraries.go.nodes[module] && !data.libraries.kegg.nodes[module]) return;
  const state = regionalEnrichmentState;
  const details = document.createElement('details');
  details.className = 'module-regional-enrichment';
  details.open = state.open;
  details.ontoggle = () => {state.open = details.open;};
  const heading = document.createElement('summary');
  heading.textContent = 'Regional GO and KEGG enrichment';
  details.append(heading);
  const group = document.createElement('div');
  group.className = 'regional-enrichment-controls';
  function optionPicker(label,id,options,current) {
    const wrap=document.createElement('label'), input=document.createElement('select');
    wrap.textContent=label;
    input.id=id;
    for (const [value,text] of options) input.add(new Option(text,value));
    input.value=current;
    wrap.append(input); group.append(wrap);
    return input;
  }
  const library = optionPicker('Annotation library','regional-enrichment-library',[['go','GO'],['kegg','KEGG']],state.library);
  const mode = optionPicker('Terms to show','regional-enrichment-mode',[
    ['regional','Regional significant terms'],['repeat','Repeated in whole and region'],['all','All significant terms']
  ],state.mode);
  const searchLabel=document.createElement('label'), search=document.createElement('input');
  searchLabel.textContent='Find a term';
  search.type='search'; search.placeholder='Term name or ID'; search.id='regional-enrichment-search'; search.value=state.query;
  searchLabel.append(search); group.append(searchLabel); details.append(group);

  const overlap=document.createElement('p'); overlap.className='secondary'; overlap.id='regional-enrichment-counts';
  const scroll=document.createElement('div'); scroll.className='regional-enrichment-scroll';
  const more=document.createElement('button'); more.type='button'; more.className='secondary';
  const note=document.createElement('p'); note.className='secondary';
  note.textContent=`Same term ID and q < ${data.q_max} in both scopes for a repeated hit. — no significant hit · n/a no regional test. ${data.note}`;
  details.append(overlap,scroll,more,note);
  pane.append(details);
  let limit=15;

  function render() {
    state.library=library.value; state.mode=mode.value; state.query=search.value;
    const collection=data.libraries[state.library];
    const node=collection.nodes[module];
    if (!node) {
      overlap.textContent='Regional enrichment was unavailable for this module.';
      scroll.replaceChildren(); more.hidden=true; return;
    }
    const totals=data.regions.map(()=>0), visible=[], query=state.query.trim().toLowerCase();
    for (const [index,whole,...qvalues] of node.hits) {
      const [code, rawLabel, category]=collection.terms[index];
      const label=rawLabel.replace(/ - Homo sapiens \(human\)$/,'');
      const any=qvalues.some(q=>q!==null);
      const shared=qvalues.map(q=>q!==null && whole!==null);
      shared.forEach((hit,i)=>{if(hit)totals[i]++;});
      const repeated=shared.some(Boolean);
      if ((state.mode==='repeat' && !repeated) || (state.mode==='regional' && !any)) continue;
      if (query && !`${code} ${label} ${category}`.toLowerCase().includes(query)) continue;
      visible.push({code,label,category,whole,qvalues,shared,repeated,best:Math.min(1,...qvalues.filter(q=>q!==null))});
    }
    overlap.textContent='Repeated with the whole module · '+data.regions.map((r,i)=>`${r}: ${node.tested[i]?totals[i]:'not tested'}`).join(' · ');
    scroll.replaceChildren();
    if (!visible.length) {
      more.hidden=true;
      const empty=document.createElement('p'); empty.className='secondary'; empty.textContent='No terms match this view.'; scroll.append(empty); return;
    }
    visible.sort((a,b)=>Number(b.repeated)-Number(a.repeated)||a.best-b.best||(a.whole??1)-(b.whole??1)||a.code.localeCompare(b.code));
    const table=document.createElement('table'), head=table.createTHead().insertRow(), body=table.createTBody();
    table.setAttribute('aria-label','Whole-module and regional adjusted enrichment p-values');
    for (const value of ['Term','Whole q',...data.regions.map(r=>r+' q')]) {
      const cell=document.createElement('th'); cell.scope='col'; cell.textContent=value; head.append(cell);
    }
    for (const hit of visible.slice(0,limit)) {
      const row=body.insertRow(), term=document.createElement('th'), code=document.createElement('small');
      term.scope='row'; term.textContent=hit.label;
      code.textContent=hit.code; term.append(code); row.append(term);
      function score(q,tested,shared,region) {
        const cell=row.insertCell(); cell.textContent=!tested?'n/a':q===null?'—':q.toPrecision(3);
        if(shared) {
          cell.className='regional-enrichment-repeat';
          cell.title=`Significant in ${region} and the whole module`;
          cell.setAttribute('aria-label',`${cell.textContent}, repeated in ${region} and whole module`);
        }
      }
      score(hit.whole,true,false,null);
      hit.qvalues.forEach((q,i)=>score(q,node.tested[i],hit.shared[i],data.regions[i]));
    }
    scroll.append(table);
    more.hidden=visible.length<=limit;
    more.textContent=`Show more (${Math.min(limit,visible.length)} of ${visible.length})`;
  }
  for(const input of [library,mode,search]) input.addEventListener(input===search?'input':'change',()=>{limit=15;render();});
  more.addEventListener('click',()=>{limit+=20;render();});
  render();
}
