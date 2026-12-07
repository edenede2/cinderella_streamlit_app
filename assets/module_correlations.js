function bindModuleCorrelations(data) {
  const root=document.getElementById('module-correlations');
  const charts=document.getElementById('module-corr-charts');
  const summary=document.getElementById('module-corr-summary');
  const unavailable=document.getElementById('module-corr-unavailable');
  const decoded=new WeakMap();
  let active='';

  function signed(value) {
    return (value>0?'+':'')+value.toFixed(3);
  }

  function color(value) {
    if(value===null) return '#dce4ea';
    const edge=value<0?[173,70,30]:[34,93,155];
    return 'rgb('+[250,251,252].map((base,i)=>Math.round(base+Math.abs(value)*(edge[i]-base))).join(',')+')';
  }

  function decode(block) {
    if(decoded.has(block)) return decoded.get(block);
    function vector(text) {
      const bytes=Uint8Array.from(atob(text),c=>c.charCodeAt(0));
      return new DataView(bytes.buffer);
    }
    function value(view,index) {
      const number=view.getInt16(index*2,true);
      return number===-32768 ? null : number/10000;
    }
    const index=new Map(block.nodes.map((n,i)=>[n,i]));
    const triangle=vector(block.pairs);
    const phenotypes=new Map(Object.entries(block.phenotypes).map(([id,[n,values]])=>[id,[n,vector(values)]]));
    const result={
      pair(a,b) {
        const i=Math.max(index.get(a),index.get(b)), j=Math.min(index.get(a),index.get(b));
        return value(triangle,i*(i+1)/2+j);
      },
      phenotype(module,outcome) {
        return value(phenotypes.get(outcome)[1],index.get(module));
      },
      phenotypeN(outcome) { return phenotypes.get(outcome)[0]; }
    };
    decoded.set(block,result);
    return result;
  }

  const name=id=>data.names[id] || id;
  function el(tag, text, className) {
    const item=document.createElement(tag);
    if(text) item.textContent=text;
    if(className) item.className=className;
    return item;
  }

  function download(title, rows, cols, cell, size) {
    function quote(value) {
      const word=String(value??'');
      return '"'+word.replace(/"/g,'""')+'"';
    }
    const lines=[['row','column','pearson_r','paired_donors']];
    for(let y=0;y<rows.length;y++) for(let x=0;x<cols.length;x++) {
      lines.push([name(rows[y]),name(cols[x]),cell(y,x),size(x)]);
    }
    const url=URL.createObjectURL(new Blob([lines.map(row=>row.map(quote).join(',')).join('\n')],
                                          {type:'text/csv;charset=utf-8'}));
    const link=el('a');
    link.href=url;
    link.download=title.toLowerCase().replace(/[^a-z]+/g,'-')+'.csv';
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(()=>URL.revokeObjectURL(url),1500);
  }

  function heatmap(title, mode, rows, cols, cell, size, target) {
    const toolbar=el('div',null,'module-corr-toolbar');
    const heading=el('h3',title);
    const button=el('button','Download CSV');
    button.type='button';
    button.setAttribute('aria-label','Download '+title+' CSV');
    button.addEventListener('click',()=>download(title,rows,cols,cell,size));
    toolbar.append(heading,button);
    const message=el('div','Point to a cell, or use arrow keys on the matrix, to read the correlation and donor count.',
                     'module-corr-readout');
    message.id='module-corr-'+mode+'-readout';
    message.setAttribute('aria-live','polite');
    const scroll=el('div',null,'module-corr-scroll');
    scroll.dataset.matrix=mode;
    const canvas=el('canvas');
    canvas.tabIndex=0;
    canvas.setAttribute('aria-label',title+' heatmap');
    canvas.setAttribute('aria-describedby',message.id);
    scroll.append(canvas);
    charts.append(toolbar,message,scroll);

    const grid=mode==='phenotype'? Math.max(26,Math.min(86,Math.floor(560/cols.length))) : Math.max(12,Math.min(22,Math.floor(650/cols.length)));
    const side=mode==='phenotype'?15:grid;
    const left=148, top= mode==='phenotype'?146:109;
    const w=left+grid*cols.length+30, h=top+side*rows.length+12;
    const scale=Math.min(window.devicePixelRatio||1,2);
    canvas.width=Math.ceil(w*scale); canvas.height=Math.ceil(h*scale);
    canvas.style.width=w+'px'; canvas.style.height=h+'px';
    const context=canvas.getContext('2d');
    context.scale(scale,scale);
    let row=0,column=0,highlight=false;

    function draw() {
      context.fillStyle='#fff';
      context.fillRect(0,0,w,h);
      for(let y=0;y<rows.length;y++) for(let x=0;x<cols.length;x++) {
        context.fillStyle=color(cell(y,x));
        context.fillRect(left+x*grid,top+y*side,grid,side);
      }
      context.fillStyle='#314b63';
      context.font='11px system-ui';
      context.textBaseline='middle';
      context.textAlign='right';
      for(let y=0;y<rows.length;y++) context.fillText(name(rows[y]),left-7,top+(y+.5)*side,left-15);
      context.textAlign='left';
      for(let x=0;x<cols.length;x++) {
        context.save();
        context.translate(left+(x+.5)*grid, top-6);
        context.rotate(-Math.PI*.43);
        context.fillStyle=cols[x]===target?'#172e49':'#314b63';
        context.font=(cols[x]===target?'bold ':'')+'11px system-ui';
        context.fillText(name(cols[x]),0,0,top-14);
        context.restore();
      }
      if(highlight) {
        context.strokeStyle='#0b243a';
        context.lineWidth=2;
        context.strokeRect(left+column*grid+1,top+row*side+1,grid-2,side-2);
      }
    }

    function show(y,x,scrollToCell=false) {
      row=y; column=x; highlight=true;
      const r=cell(row,column);
      message.textContent=name(rows[row])+' × '+name(cols[column])+' · '+
          (r===null?'Unavailable':'r = '+signed(r))+' · '+size(column)+' paired donors';
      draw();
      if(scrollToCell) {
        const x=left+column*grid, y=top+row*side;
        if(x<scroll.scrollLeft||x+grid>scroll.scrollLeft+scroll.clientWidth) scroll.scrollLeft=x-grid;
        if(y<scroll.scrollTop||y+side>scroll.scrollTop+scroll.clientHeight) scroll.scrollTop=y-side;
      }
    }

    function point(event) {
      const box=canvas.getBoundingClientRect();
      const x=Math.floor((event.clientX-box.left-left)/grid);
      const y=Math.floor((event.clientY-box.top-top)/side);
      if(y>=0&&y<rows.length&&x>=0&&x<cols.length&&(y!==row||x!==column||!highlight)) show(y,x);
    }
    canvas.addEventListener('pointermove',point);
    canvas.addEventListener('click',point);
    canvas.addEventListener('focus',()=>show(row,column));
    canvas.addEventListener('keydown',event=>{
      const moves={ArrowUp:[-1,0],ArrowDown:[1,0],ArrowLeft:[0,-1],ArrowRight:[0,1]};
      const change=moves[event.key];
      if(!change) return;
      event.preventDefault();
      const y=Math.max(0,Math.min(rows.length-1,row+change[0]));
      const x=Math.max(0,Math.min(cols.length-1,column+change[1]));
      show(y,x,true);
    });
    draw();
  }

  function setModels(ids) {
    if(!data) {root.hidden=true;return;}
    const valid=ids.map(id=>data.models[id]).filter(Boolean);
    const signature=valid.map(v=>v.join('|')).join(';');
    if(signature===active && charts.childElementCount) return;
    active=signature;
    charts.replaceChildren();
    const [context,,target]=valid[0] || [];
    const block=data.contexts[context];
    if(!block || valid.some(x=>x[0]!==context)) {
      summary.textContent='';
      unavailable.hidden=false;
      return;
    }
    unavailable.hidden=true;
    const rows=[...new Set(valid.flatMap(x=>data.rosters[x[1]]))].sort((a,b)=>name(a).localeCompare(name(b),undefined,{numeric:true}));
    const outs=Object.keys(block.phenotypes).sort((a,b)=>Number(b===target)-Number(a===target));
    const assay=decode(block);
    summary.textContent=rows.length+' module scores · '+block.n+' network donors · '+block.method+
        '. Phenotype cells use available paired donors within that cohort.';
    heatmap('Modules × phenotypes','phenotype',rows,outs,(y,x)=>assay.phenotype(rows[y],outs[x]),
            x=>assay.phenotypeN(outs[x]),target);
    heatmap('Modules × modules','module',rows,rows,(y,x)=>assay.pair(rows[y],rows[x]),()=>block.n);
  }

  return {setModels, setModel(model){setModels([model]);}};
}
