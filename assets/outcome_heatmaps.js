function bindOutcomeVisuals(data) {
  const $ = id=>document.getElementById(id);
  const nodeLabel = id=>data.nodes[id].label;
  const light = [248,250,252];
  const negative = [182,85,33];
  const positive = [34,93,155];
  const frequency = [36,83,135];
  let model, rows, currentRows, direct, upstream;

  function mix(t, end) {
    return 'rgb('+light.map((start,i)=>Math.round(start+t*(end[i]-start))).join(',')+')';
  }
  function signed(r) {
    return (r>0?'+':'')+r.toFixed(2);
  }
  function percent(selected, total) {
    return (100*selected/total).toFixed(0)+'%';
  }
  function context() {
    return [nodeLabel(model.target),model.panel,model.sample,model.view,model.n+' donors',
            model.pathology,'Demographics '+(model.demographics?'on':'off'),
            'Cell signatures '+(model.cells?'on':'off')].filter(Boolean).join(' · ');
  }
  function fileName(kind) {
    return data.nodes[model.target].id+'_'+model.model+'_'+kind+'.png';
  }
  function download(canvas, file) {
    canvas.toBlob(blob=>{
      if (!blob) return;
      const url=URL.createObjectURL(blob);
      const link=document.createElement('a');
      link.href=url;
      link.download=file;
      document.body.append(link);
      link.click();
      link.remove();
      setTimeout(()=>URL.revokeObjectURL(url),1500);
    },'image/png');
  }
  function render() {
    const query = $('heatmap-query').value.trim().toLowerCase();
    const sort = $('heatmap-sort').value;
    currentRows = rows.filter(row=>nodeLabel(row[0]).toLowerCase().includes(query)||
                                data.nodes[row[0]].id.toLowerCase().includes(query));
    const alphabet = (a,b)=>nodeLabel(a[0]).localeCompare(nodeLabel(b[0]),undefined,{numeric:true});
    const comparators = {
      frequency:(a,b)=>b[2]-a[2]||Math.abs(b[1])-Math.abs(a[1])||alphabet(a,b),
      correlation:(a,b)=>Math.abs(b[1])-Math.abs(a[1])||b[2]-a[2]||alphabet(a,b),
      node:alphabet,
    };
    currentRows.sort(comparators[sort]);
    const table = $('heatmap-values');
    table.replaceChildren();
    const fragment=document.createDocumentFragment();
    for (const [source,r,selected,eligible] of currentRows) {
      const row=document.createElement('tr');
      const name=document.createElement('th');
      name.scope='row';
      name.textContent=nodeLabel(source);
      row.append(name);
      const corr=document.createElement('td');
      corr.textContent=signed(r);
      corr.title='Rank-normal correlation r = '+r.toFixed(4);
      corr.style.backgroundColor=mix(Math.abs(r),r<0?negative:positive);
      if(Math.abs(r)>.70) corr.style.color='#fff';
      const count=document.createElement('td');
      count.textContent=percent(selected,model.N_boot);
      count.title=selected+'/'+model.N_boot+' draws selected · '+eligible+'/'+model.N_boot+' draws eligible';
      count.style.backgroundColor=mix(selected/model.N_boot,frequency);
      if(selected/model.N_boot>.70) count.style.color='#fff';
      row.append(corr,count);
      fragment.append(row);
    }
    table.append(fragment);
    $('heatmap-status').textContent = currentRows.length+' of '+rows.length+' candidates · '+model.n+' donors';
    $('heatmap-png').disabled = currentRows.length===0;
  }
  function setModel(current) {
    model=current;
    rows=data.outcomeHeatmaps[current.model]||[];
    direct=new Map(rows.map(row=>[row[0],row[1]]));
    upstream=new Map(data.edgeCorrelations[current.upstream.split('u',1)[0]]||[]);
    render();
  }
  function correlation(edge) {
    const [a,b]=edge;
    return b===model.target?direct.get(a):upstream.get(a*data.nodes.length+b);
  }
  function routeText(edge) {
    const r=correlation(edge);
    return Number.isFinite(r)?' · r = '+signed(r):'';
  }
  function edgeLabel(edge,a,b,isFocus) {
    const mode=$('edge-correlation-labels').value;
    if(mode==='off'||(mode==='path'&&!isFocus)) return null;
    const r=correlation(edge);
    if(!Number.isFinite(r)) return null;
    return {text:signed(r),x:(a[0]+b[0])/2-(a[0]===b[0]?12.75:0),y:(a[1]+b[1])/2-8,focused:isFocus};
  }
  function paintLabels(ctx, marks, font) {
    ctx.setLineDash([]);
    ctx.font='600 '+Math.max(10,font-1)+'px system-ui';
    ctx.textAlign='center';
    ctx.textBaseline='middle';
    for (const mark of marks.filter(m=>!m.focused).concat(marks.filter(m=>m.focused))) {
      const width=ctx.measureText(mark.text).width;
      ctx.fillStyle='rgba(255,255,255,.92)';
      ctx.fillRect(mark.x-width/2-3,mark.y-7,width+6,14);
      ctx.fillStyle=mark.focused?'#92243f':'#304a60';
      ctx.fillText(mark.text,mark.x,mark.y);
    }
    ctx.textAlign='start';
  }
  function graphPng() {
    const source=$('graph'), picture=document.createElement('canvas');
    picture.width=Math.max(source.width,920);
    picture.height=source.height+88;
    const ctx=picture.getContext('2d');
    ctx.fillStyle='#fff';
    ctx.fillRect(0,0,picture.width,picture.height);
    ctx.fillStyle='#202f3e';
    ctx.font='600 19px system-ui';
    ctx.fillText('Network for '+nodeLabel(model.target),18,27,picture.width-36);
    ctx.font='13px system-ui';
    ctx.fillText(context(),18,49,picture.width-36);
    ctx.fillText('Edge labels show rank-normal correlation (r) at the current display setting.',18,69,picture.width-36);
    ctx.drawImage(source,0,88);
    download(picture,fileName('network'));
  }
  function heatmapsPng() {
    if(!currentRows.length) return;
    const image=document.createElement('canvas');
    const header=125,rowHeight=24;
    image.width=1100;
    image.height=header+currentRows.length*rowHeight+22;
    const ctx=image.getContext('2d');
    ctx.fillStyle='#fff';
    ctx.fillRect(0,0,image.width,image.height);
    ctx.fillStyle='#202f3e';
    ctx.font='600 22px system-ui';
    ctx.fillText('Correlations and selection frequencies for the outcome',22,30);
    ctx.font='13px system-ui';
    ctx.fillText(context(),22,53,image.width-44);
    ctx.fillText('Correlation range −1 to +1 · Selection frequency 0% to 100% over '+model.N_boot+' bootstrap draws',22,75);
    const widths=[510,246,276];
    const columns=[22,544,802];
    ctx.font='600 14px system-ui';
    ['Candidate node','Correlation (r)','Selection frequency'].forEach((name,i)=>ctx.fillText(name,columns[i],105));
    ctx.textBaseline='middle';
    currentRows.forEach(([source,r,selected],i)=>{
      const y=header+i*rowHeight;
      ctx.fillStyle=i%2?'#f4f6f9':'#fff';
      ctx.fillRect(columns[0],y,widths[0],rowHeight-1);
      ctx.fillStyle='#223747';
      ctx.font='14px system-ui';
      ctx.fillText(nodeLabel(source),columns[0]+6,y+rowHeight/2,widths[0]-12);
      ctx.fillStyle=mix(Math.abs(r),r<0?negative:positive);
      ctx.fillRect(columns[1],y,widths[1],rowHeight-1);
      ctx.fillStyle=Math.abs(r)>.70?'#fff':'#223747';
      ctx.fillText(signed(r),columns[1]+10,y+rowHeight/2);
      ctx.fillStyle=mix(selected/model.N_boot,frequency);
      ctx.fillRect(columns[2],y,widths[2],rowHeight-1);
      ctx.fillStyle=selected/model.N_boot>.70?'#fff':'#223747';
      ctx.fillText(percent(selected,model.N_boot),columns[2]+10,y+rowHeight/2);
    });
    download(image,fileName('outcome_heatmaps'));
  }
  $('heatmap-query').addEventListener('input',render);
  $('heatmap-sort').addEventListener('change',render);
  $('graph-png').addEventListener('click',graphPng);
  $('heatmap-png').addEventListener('click',heatmapsPng);
  return {setModel,routeText,edgeLabel,paintLabels};
}
