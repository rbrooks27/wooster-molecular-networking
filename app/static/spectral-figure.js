/* Shared scientific figure renderer. No analytical scoring or graph mutation. */
'use strict';
const SpectralFigure = (() => {
  const lowerBound=(a,x,upper=false)=>{let l=0,h=a.length;while(l<h){const m=(l+h)>>>1;if(a[m]<x||(upper&&a[m]===x))l=m+1;else h=m;}return l;};
  function series(s,mode){
    if(mode==='raw')return {mz:s.raw.mz,intensity:s.raw.intensity,base:s.raw.base_peak_intensity,indices:null};
    const mz=[],intensity=[],indices=[];let base=0;
    for(const p of s.processed){mz.push(p.mz);intensity.push(p.intensity);indices.push(p.raw_index);base=Math.max(base,p.intensity);}
    return {mz,intensity,indices,base};
  }
  const fullRange=ss=>[0,Math.ceil(Math.max(...ss.map(s=>s.mz.at(-1)||0))*1.03)||1];
  function clampRange(lo,hi,full){
    if(!Number.isFinite(lo)||!Number.isFinite(hi)||!Number.isFinite(hi-lo)||hi<=lo)return null;
    const total=full[1]-full[0], min=Math.min(total,Math.max(1e-6,total*1e-9));
    const width=Math.min(total,Math.max(min,hi-lo));
    const start=Math.max(full[0],Math.min(full[1]-width,lo+(hi-lo-width)/2));
    return [start,start+width];
  }
  function scene(data,mode,method,range,width,height,colors,annotations='none',publication=false){
    const [lo,hi]=range, left=publication?70:52,right=width-(publication?28:24),top=publication?125:30,bottom=height-(publication?145:48),mid=(top+bottom)/2,span=(bottom-top)/2;
    const x=m=>left+(m-lo)/(hi-lo)*(right-left), ss=[series(data.a,mode),series(data.b,mode)], result=data.results[method];
    const commands=[];let labelCount=0, eligibleLabelCount=0;
    const text=(x,y,value,fill=colors.text,size=11,align='center',rotate=0,bold=false)=>commands.push({type:'text',x,y,value:String(value),fill,size,align,rotate,bold});
    const lines=(segments,stroke,width=1,dash=[],alpha=1)=>{if(segments.length)commands.push({type:'lines',segments,stroke,width,dash,alpha});};
    const tickCount=Math.max(2,Math.floor((right-left)/95));
    const target=(hi-lo)/tickCount, magnitude=10**Math.floor(Math.log10(target));
    const step=([1,2,2.5,5,10].find(n=>n*magnitude>=target)||10)*magnitude;
    const decimals=Math.min(12,Math.max(0,Math.ceil(-Math.log10(step))+1));
    const grid=[];for(let k=Math.ceil(lo/step);k<=Math.floor(hi/step);k++){const m=k*step,px=x(m);grid.push([px,top,px,bottom]);text(px,bottom+(publication?60:16),Number(m.toFixed(decimals)));}
    // Grid first; labels do not overlap it vertically.
    commands.unshift({type:'lines',segments:grid,stroke:colors.grid,width:1,dash:[],alpha:1});
    lines([[left,mid,right,mid]],colors.text,1.2);
    for(const [y,t] of [[top,'100'],[mid,'0'],[bottom,'100']])text(left-9,y+4,t,colors.text,11,'right');
    text(15,mid,'Relative intensity (%)',colors.text,11,'center',-90);
    text((left+right)/2,bottom+(publication?78:34),'Fragment m/z',colors.text,12);
    if(publication){
      text(left,21,'MS/MS spectral comparison',colors.text,17,'left',0,true);
      text(left,40,`${method==='cosine'?'Standard':'Modified'} cosine: ${result.score.toFixed(5)}  ·  ${result.matched_peaks} matched pairs  ·  Effective method: ${result.effective_method}`,colors.text,12,'left');
      text(left,57,`Profile: ${data.preprocessing_profile}  ·  ${mode==='raw'?'Original exported MGF':'Processed'} peaks  ·  m/z ${Number(lo.toPrecision(9))}–${Number(hi.toPrecision(9))}`,colors.text,11,'left');
      text(left,height-29,'Bold: matched  ·  Dashed bold: shifted  ·  Dotted gray: label guides',colors.text,10,'left');
      text(left,height-13,'Independent full-mode base peaks = 100%  ·  Spectral similarity is not chemical identification',colors.text,10,'left');
    }
    for(const [i,s] of [data.a,data.b].entries()){
      const p=ss[i],sign=i?1:-1,c=i?colors.b:colors.a;
      const matched=new Map(result.matches.map(m=>[result.source===s.id?m.source_index:m.target_index,m.shift_da!==0]));
      text(left,i?bottom+16:publication?72:17,publication?`${i?'B':'A'}: ${s.id} · precursor m/z ${s.precursor_mz.toFixed(5)}`:`${i?'B':'A'}: ${s.id}`,c,11,'left',0,true);
      // In publication layout, lower feature title is placed separately from tick labels.
      if(i&&publication){const t=commands.at(-1);t.y=height-52;}
      else if(i){commands.at(-1).y=height-9;commands.at(-1).x=left;}
      const groups=[[],[],[]],candidates=[];
      for(let j=lowerBound(p.mz,lo),end=lowerBound(p.mz,hi,true);j<end;j++){
        const idx=p.indices?p.indices[j]:j,kind=matched.has(idx)?matched.get(idx)?2:1:0;
        const px=x(p.mz[j]),intensity=p.base>0?p.intensity[j]/p.base:0,py=mid+sign*span*intensity;
        groups[kind].push([px,mid,px,py]);
        if(annotations!=='none')candidates.push({px,py,kind,intensity,mz:p.mz[j],idx});
      }
      lines(groups[0],c,.85,[],.65);lines(groups[1],c,2.2);lines(groups[2],c,2.2,[4,3]);
      if(annotations==='none')continue;
      // Matched peaks first; then high-intensity peaks. Labels in three dedicated lanes
      // use deterministic spacing and leader lines; omitted labels are counted.
      const ranked=candidates.sort((a,b)=>b.intensity-a.intensity||a.idx-b.idx);
      const m=ranked.filter(p=>p.kind), strongest=ranked.slice(0,8), pool=annotations==='matched'?m:annotations==='top'?strongest:[...m,...strongest.filter(p=>!p.kind)];
      eligibleLabelCount+=pool.length;
      const lanes=[[],[],[]];
      for(const p of pool){
        const label=p.mz.toFixed(5),half=label.length*3.1+3,lx=Math.max(left+half,Math.min(right-half,p.px));
        const lane=lanes.findIndex(row=>row.every(([a,b])=>lx+half<a||lx-half>b));
        if(lane<0||labelCount>=36)continue;
        lanes[lane].push([lx-half,lx+half]);
        // Keep annotations in dedicated lanes outside the intensity region.
        const y=i?bottom+13+lane*12:top-7-lane*12;
        lines([[p.px,p.py,lx,y+(i?-9:3)]],colors.text,.65,[1,3],.48);text(lx,y,label,c,10);labelCount++;
      }
    }
    if(publication&&annotations!=='none')text(right,height-29,`Labels: ${labelCount}/${eligibleLabelCount}`,colors.text,10,'right');
    return {width,height,background:colors.background,commands,labelCount,eligibleLabelCount,geometry:{left,right,mid,lo,hi,series:ss}};
  }
  function draw(ctx,s){
    ctx.fillStyle=s.background;ctx.fillRect(0,0,s.width,s.height);
    for(const c of s.commands){ctx.save();if(c.type==='text'){ctx.fillStyle=c.fill;ctx.font=`${c.bold?'600 ':''}${c.size}px Arial, sans-serif`;ctx.textAlign=c.align;ctx.translate(c.x,c.y);ctx.rotate(c.rotate*Math.PI/180);ctx.fillText(c.value,0,0);}else{ctx.strokeStyle=c.stroke;ctx.globalAlpha=c.alpha;ctx.lineWidth=c.width;ctx.setLineDash(c.dash);ctx.beginPath();for(const [x,y,x2,y2] of c.segments){ctx.moveTo(x,y);ctx.lineTo(x2,y2);}ctx.stroke();}ctx.restore();}
  }
  function svg(s,doc=document){
    const ns='http://www.w3.org/2000/svg',el=(name,attrs)=>{const n=doc.createElementNS(ns,name);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,String(v));return n;};
    const root=el('svg',{xmlns:ns,viewBox:`0 0 ${s.width} ${s.height}`,width:'7.5in',height:'3.75in',role:'img','aria-label':'MS/MS spectral comparison'});
    root.append(el('rect',{width:s.width,height:s.height,fill:s.background}));
    for(const c of s.commands){if(c.type==='text'){const t=el('text',{x:c.x,y:c.y,fill:c.fill,'font-family':'Arial, sans-serif','font-size':c.size,'font-weight':c.bold?600:400,'text-anchor':{left:'start',right:'end',center:'middle'}[c.align],transform:`rotate(${c.rotate} ${c.x} ${c.y})`});t.textContent=c.value;root.append(t);}else{const d=c.segments.map(a=>`M${a[0].toFixed(4)} ${a[1].toFixed(4)}L${a[2].toFixed(4)} ${a[3].toFixed(4)}`).join('');root.append(el('path',{d,fill:'none',stroke:c.stroke,'stroke-width':c.width,'stroke-opacity':c.alpha,'stroke-dasharray':c.dash.join(' ')||'none'}));}}
    return root;
  }
  function crc32(bytes){let c=0xffffffff;for(const b of bytes){c^=b;for(let i=0;i<8;i++)c=(c>>>1)^((c&1)?0xedb88320:0);}return(c^0xffffffff)>>>0;}
  function pngDensity(bytes,dpi){
    // Replace browser default pHYs with actual physical resolution (pixels/metre).
    const dv=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength),chunk=new Uint8Array(21),v=new DataView(chunk.buffer);v.setUint32(0,9);chunk.set([112,72,89,115],4);v.setUint32(8,Math.round(dpi/.0254));v.setUint32(12,Math.round(dpi/.0254));chunk[16]=1;v.setUint32(17,crc32(chunk.subarray(4,17)));
    const parts=[bytes.subarray(0,8)];let pos=8;
    while(pos+12<=bytes.length){const size=dv.getUint32(pos),end=pos+size+12;if(end>bytes.length)throw new Error('Invalid PNG chunk');const name=String.fromCharCode(...bytes.subarray(pos+4,pos+8));if(name!=='pHYs')parts.push(bytes.subarray(pos,end));if(name==='IHDR')parts.push(chunk);pos=end;}
    if(pos!==bytes.length)throw new Error('Invalid PNG length');return new Blob(parts,{type:'image/png'});
  }
  async function png(s,dpi){if(![300,600].includes(dpi))throw new Error('Unsupported resolution');const canvas=document.createElement('canvas');canvas.width=7.5*dpi;canvas.height=3.75*dpi;const ctx=canvas.getContext('2d');ctx.scale(canvas.width/s.width,canvas.height/s.height);draw(ctx,s);const blob=await new Promise((resolve,reject)=>canvas.toBlob(b=>b?resolve(b):reject(new Error('PNG encoder unavailable')),'image/png'));return pngDensity(new Uint8Array(await blob.arrayBuffer()),dpi);}
  function printFigure(s,name){
    const win=window.open('','_blank','popup,width=1000,height=650');if(!win)throw new Error('Allow popups for the figure preview');
    try{win.opener=null;const doc=win.document;doc.title=name;const style=doc.createElement('style');style.textContent='body{margin:16px;font:14px Arial,sans-serif;background:white;color:black} svg{display:block;max-width:100%;height:auto} @page{size:7.5in 3.75in;margin:0} @media print{body{margin:0} .print-controls{display:none} svg{width:7.5in;height:3.75in;max-width:none;break-inside:avoid}}';doc.head.append(style);const controls=doc.createElement('div');controls.className='print-controls';const button=doc.createElement('button');button.textContent='Print / Save as PDF';button.addEventListener('click',()=>win.print());const info=doc.createElement('p');info.textContent='Choose Save as PDF at 100% scale; disable headers and footers. Requested page size: 7.5 × 3.75 in.';controls.append(button,info);doc.body.replaceChildren(controls,svg(s,doc));win.focus();}catch(error){win.close();throw error;}
  }
  return {lowerBound,series,fullRange,clampRange,scene,draw,svg,png,pngDensity,printFigure};
})();
if(typeof module!=='undefined'&&module.exports)module.exports=SpectralFigure;
