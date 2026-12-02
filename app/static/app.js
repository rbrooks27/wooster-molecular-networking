/* Experimental graph explorer. The saved graph is filtered, never rescored in the browser. */
'use strict';
let cy, payload, requestSequence = 0, selected = [], nextSlot = 0, focusId = null;
let nodesById = new Map(), degree = new Map(), visibleEdges = [], baseEdges = new Map();
const $ = id => document.getElementById(id);
const slider = $('similaritySlider'), search = $('nodeSearch'), mode = $('datasetMode');
const profileMode = $('profileMode');
let activeProfile = null, catalogReady = false, appliedThreshold = null;
const isExperimental = () => payload?.metadata.experimental === true;
const thresholdText = value => Number(value).toFixed(Math.max(2, (String(value).split('.')[1] || '').length));
const number = (v, places = 4) => Number.isFinite(v) ? v.toFixed(places) : 'Not available';
function elem(tag, cls, text) {
  const e = document.createElement(tag);
  if (cls) e.className = cls;
  if (text !== undefined) e.textContent = String(text);
  return e;
}
function detailRow(label, value) {
  const row = elem('div', 'detail-row');
  const text=String(value ?? 'Not available');
  row.append(elem('span', 'key', label), elem('span', /^[-+]?\d+(?:\.\d+)?(?: min)?$/.test(text)?'value numeric-value':'value', text));
  return row;
}
function statusOf(n) {
  if (!isExperimental()) return 'Synthetic feature';
  if (!n.has_msms) return 'No MS/MS available';
  return degree.get(n.id) ? 'Connected at current cutoff' : 'MS/MS available; no retained edge at current cutoff';
}
function inspectNode(n) {
  const wrapper = elem('div');
  wrapper.append(elem('div', 'detail-kind', 'MOLECULAR FEATURE'), elem('h3', 'details-title', n.id), elem('div','details-sub',statusOf(n)));
  for (const [key,value] of [['Precursor m/z',number(n.mz)],['Retention time',`${number(n.rt_min,3)} min`],['Polarity',n.polarity],['Annotation',n.annotation || 'Unannotated'],['Visible degree',degree.get(n.id) || 0]]) wrapper.append(detailRow(key,value));
  if (isExperimental()) {
    for (const [key,value] of [['Adduct',n.adduct],['Charge',n.charge],['Raw fragment peaks',n.raw_peak_count]]) wrapper.append(detailRow(key,value));
    for (const key of ['Formula','Ontology','INCHIKEY','SMILES']) if (n.feature_metadata?.[key]) wrapper.append(detailRow(key,n.feature_metadata[key]));
    const abundance = elem('details'); abundance.append(elem('summary','','Sample abundances (MS-DIAL)'));
    for (const [name,value] of Object.entries(n.abundances || {})) abundance.append(detailRow(name,value));
    wrapper.append(abundance);
  }
  wrapper.append(elem('p','caution',isExperimental()?'MS-DIAL candidate labels are not confirmed identities. Absence of a retained edge does not prove chemical dissimilarity.':'All values are synthetic; no chemical identification is represented.'));
  $('details').replaceChildren(wrapper);
}
function inspectEdge(e) {
  const wrapper = elem('div');
  wrapper.append(elem('div','detail-kind','RETAINED RELATIONSHIP'),elem('h3','details-title',`${e.source} ↔ ${e.target}`));
  wrapper.append(detailRow(isExperimental()?'Spectral cosine':'Illustrative weight',number(e.score,5)));
  if (isExperimental()) {
    wrapper.append(detailRow('Effective method',e.effective_method),detailRow('Matched peaks',e.matched_peaks),detailRow('Target − source precursor m/z',number(e.precursor_delta_mz,5)));
    const table=elem('table','evidence-table'); table.append(elem('caption','','Matched fragment evidence (Da/e)'));
    const head=elem('thead'), hr=elem('tr');
    for(const label of ['Source m/z','Target m/z','Shift','Error']) hr.append(elem('th','',label));
    head.append(hr); table.append(head);
    const body=elem('tbody');
    for(const m of e.matches || []) {const row=elem('tr'); for(const v of [m.source_mz,m.target_mz,m.shift_da,m.mass_error_da]) row.append(elem('td','',number(v,5))); body.append(row);}
    table.append(body);
    const disclosure=elem('details','inspector-evidence'); disclosure.append(elem('summary','',`Matched fragment evidence · ${e.matched_peaks} pairs`));
    const scroller=elem('div','inspector-table-scroll'); scroller.tabIndex=0; scroller.setAttribute('role','region'); scroller.setAttribute('aria-label','Matched fragment evidence table'); scroller.append(table); disclosure.append(scroller); wrapper.append(disclosure);
    wrapper.append(detailRow('Fragment tolerance (Da)',payload.metadata.scoring_parameters.scoring.fragment_tolerance_da));
  }
  wrapper.append(elem('p','caution',isExperimental()?'Calculated spectral agreement, not proof of structural identity or a transformation pathway. GNPS equivalence has not been established.':'Illustrative weight, not measured MS/MS similarity.'));
  $('details').replaceChildren(wrapper);
}
function showEmptyInspector() {
  const wrapper=elem('div','empty-inspector'); wrapper.append(elem('div','empty-icon','◎'),elem('h3','','Nothing selected'),elem('p','','Select a feature or relationship to inspect its evidence.'));
  $('details').replaceChildren(wrapper);
}
function pairKey(a,b) { return JSON.stringify([a,b].sort()); }
function renderComparison() {
  for(const [i,id] of ['comparisonA','comparisonB'].entries()) {
    const n=nodesById.get(selected[i]);
    $(id).textContent=n?`${i?'B':'A'} — Feature ${n.id}\n${number(n.mz)} m/z · ${number(n.rt_min,3)} min\n${n.annotation || 'Unannotated'}\n${statusOf(n)}`:`${i?'B':'A'} — Select a feature`;
  }
  $('comparisonHint').textContent=`Next selection: ${nextSlot?'B (blue)':'A (red)'}`;
  const e=baseEdges.get(pairKey(selected[0],selected[1]));
  const both=selected.length===2 && selected[0] && selected[1];
  $('comparisonEvidence').replaceChildren();
  if(both) {
    if(e) {
      $('comparisonEvidence').append(elem('p','',`${isExperimental()?'Cosine':'Weight'}: ${number(e.score,5)}${isExperimental()?` · ${e.matched_peaks} matched peaks`:''}${e.score < Number(slider.value)?' · Below display cutoff':''}`));
      const button=elem('button','button-outline','Inspect relationship'); button.type='button'; button.addEventListener('click',()=>inspectEdge(e)); $('comparisonEvidence').append(button);
    } else $('comparisonEvidence').append(elem('p','','No retained relationship in the saved graph. This does not establish a zero similarity score.'));
  }
  syncSpectralPanel();
  if(both && isExperimental()) {
    const button=elem('button','button-primary','Compare MS/MS'); button.type='button';
    button.disabled=!selected.every(id=>nodesById.get(id)?.has_msms);
    button.addEventListener('click',runSpectralComparison); $('comparisonEvidence').append(button);
  }
  if(cy) {cy.nodes().removeClass('slot-a-node slot-b-node'); for(let i=0;i<2;i++) if(selected[i]) cy.getElementById(selected[i]).addClass(i?'slot-b-node':'slot-a-node');}
}
function selectFeature(id) {
  const n=nodesById.get(id); if(!n) return;
  if(!selected.includes(id)) {selected[nextSlot]=id; nextSlot=1-nextSlot;}
  focusId=id; inspectNode(n); updateView(false); renderComparison();
}
function updateView(fit=false) {
  if(!payload) return;
  const threshold=Number(slider.value); appliedThreshold=threshold; $('thresholdValue').textContent=thresholdText(threshold);
  visibleEdges=payload.edges.filter(e=>e.score>=threshold);
  degree=new Map(payload.nodes.map(n=>[n.id,0]));
  const parent=new Map(payload.nodes.map(n=>[n.id,n.id]));
  function root(id) {while(parent.get(id)!==id){parent.set(id,parent.get(parent.get(id))); id=parent.get(id);} return id;}
  for(const e of visibleEdges) {degree.set(e.source,degree.get(e.source)+1);degree.set(e.target,degree.get(e.target)+1); parent.set(root(e.source),root(e.target));}
  const components=new Set(payload.nodes.map(n=>root(n.id))).size;
  $('statFeatures').textContent=payload.nodes.length.toLocaleString(); $('statEdges').textContent=visibleEdges.length.toLocaleString(); $('statComponents').textContent=components.toLocaleString(); $('statAnnotated').textContent=payload.stats.annotated_candidates.toLocaleString();
  const connected=payload.nodes.filter(n=>degree.get(n.id)>0).length;
  const showIds=new Set(isExperimental()?payload.nodes.filter(n=>degree.get(n.id)>0).map(n=>n.id):nodesById.keys());
  for(const id of [...selected,focusId]) if(id && nodesById.has(id)) showIds.add(id);
  const msms=payload.nodes.filter(n=>n.has_msms).length;
  $('graphSummary').textContent=isExperimental()?`${connected} connected · ${msms-connected} spectral isolates · ${payload.nodes.length-msms} without MS/MS. Showing ${showIds.size} nodes; search all features to inspect isolates.`:`Showing all ${payload.nodes.length} synthetic features.`;
  if(cy) {
    const edgeIds=new Set(visibleEdges.map(e=>e.id));
    cy.batch(()=>{
      cy.edges().forEach(e=>e.toggleClass('not-visible',!edgeIds.has(e.id())));
      cy.nodes().forEach(n=>n.toggleClass('not-visible',!showIds.has(n.id())));
      for(const id of showIds) if(!cy.getElementById(id).length) {
        const extent=cy.extent(); cy.add({group:'nodes',data:nodesById.get(id),position:{x:(extent.x1+extent.x2)/2,y:(extent.y1+extent.y2)/2}});
      }
    });
    if(fit && cy.elements(':visible').length) cy.fit(cy.elements(':visible'),40);
  }
  renderComparison();
}
function initGraph() {
  if(cy) {cy.destroy(); cy=undefined;}
  $('network').replaceChildren();
  if(typeof cytoscape==='undefined') { $('network').append(elem('div','graph-loading','Cytoscape.js could not load. Check internet access. Feature search, inspection and export still work.')); return; }
  const ids=new Set(payload.edges.flatMap(e=>[e.source,e.target]));
  const initialNodes=isExperimental()?payload.nodes.filter(n=>ids.has(n.id)):payload.nodes;
  cy=cytoscape({container:$('network'),elements:[...initialNodes.map(n=>({group:'nodes',data:n})),...payload.edges.map(e=>({group:'edges',data:e}))],style:[
    {selector:'node',style:{'background-color':'#a8bdc5',label:'data(id)','font-size':10,'color':'#4b6775','text-valign':'bottom','text-margin-y':5,width:23,height:23,'border-width':2,'border-color':'#fff'}},
    {selector:'node[?annotated]',style:{'background-color':'#287f75'}},
    {selector:'node[!has_msms]',style:{shape:'diamond'}},
    {selector:'edge',style:{width:'mapData(score, 0.3, 1, 1, 3.5)','line-color':'#aabfc5','curve-style':'bezier'}},
    {selector:'node:selected',style:{'border-width':4,'border-color':'#172a39'}},
    {selector:'edge:selected',style:{'line-color':'#2e9d86',width:5}},
    {selector:'.slot-a-node',style:{'border-width':4,'border-color':'#b91c1c'}},
    {selector:'.slot-b-node',style:{'border-width':4,'border-color':'#2563eb'}},
    {selector:'.not-visible',style:{display:'none'}}
  ],layout:{name:initialNodes.length?'cose':'grid',idealEdgeLength:70,nodeRepulsion:5000,componentSpacing:35,padding:35,animate:false},wheelSensitivity:.19});
  cy.on('tap','node',event=>selectFeature(event.target.id()));
  cy.on('tap','edge',event=>inspectEdge(event.target.data()));
  cy.on('tap',event=>{if(event.target===cy) showEmptyInspector();});
  cy.on('mouseover','node',event=>{const n=event.target.data(); $('nodeHover').textContent=`Feature ${n.id}\nPrecursor m/z ${number(n.mz)} · RT ${number(n.rt_min,3)} min\n${n.annotation || 'Unannotated'}\n${statusOf(n)}`; $('nodeHover').hidden=false;});
  cy.on('mouseout','node',()=>{$('nodeHover').hidden=true;});
}
function searchFeatures() {
  const query=search.value.trim().toLowerCase(), box=$('searchResults'); box.replaceChildren(); box.hidden=!query || !payload;
  if(box.hidden) return;
  const matches=payload.nodes.filter(n=>n.id.toLowerCase().includes(query)||(n.annotation||'').toLowerCase().includes(query));
  matches.sort((a,b)=>Number(b.id.toLowerCase()===query)-Number(a.id.toLowerCase()===query)||a.id.localeCompare(b.id));
  box.append(elem('p','',`${matches.length} matches${matches.length>30?' (first 30 shown; refine search)':''}`));
  for(const n of matches.slice(0,30)){const button=elem('button','',`${n.id} · ${number(n.mz)} m/z · ${n.annotation || 'Unannotated'} · ${statusOf(n)}`);button.type='button';button.addEventListener('click',()=>{selectFeature(n.id);search.value='';box.hidden=true;if(cy){const node=cy.getElementById(n.id);if(node.length) cy.center(node);}});box.append(button);}
}
async function loadMode() {
  const sequence=++requestSequence; const experimental=mode.value==='experimental';
  const requestedProfile=experimental?profileMode.value:null;
  activeProfile=null; appliedThreshold=null;
  $('profileField').hidden=!experimental; profileMode.disabled=!experimental || !catalogReady;
  if(cy){cy.destroy();cy=undefined;} payload=null;selected=[];nextSlot=0;focusId=null;nodesById=new Map();baseEdges=new Map();degree=new Map();visibleEdges=[];
  $('exportBtn').disabled=true;slider.disabled=true;search.disabled=true;search.value='';$('searchResults').hidden=true;$('nodeHover').hidden=true;
  $('datasetBadge').textContent=experimental?'● EXPERIMENTAL':'● SYNTHETIC DATA';
  $('datasetNotice').textContent='Loading selected dataset…';$('graphSummary').textContent='';for(const id of ['statFeatures','statEdges','statComponents','statAnnotated']) $(id).textContent='—';
  $('network').replaceChildren(elem('div','graph-loading','Loading network…'));showEmptyInspector();renderComparison();
  try {
    if(experimental && !requestedProfile) throw new Error('No saved experimental profile is available. Build an artifact and reload the page.');
    const response=await fetch(experimental?`/api/experimental/network?profile=${encodeURIComponent(requestedProfile)}`:'/api/network?min_similarity=0.30');
    const data=await response.json(); if(!response.ok) throw new Error(data.detail || `HTTP ${response.status}`);
    if(sequence!==requestSequence) return;
    payload=data; activeProfile=requestedProfile; nodesById=new Map(data.nodes.map(n=>[n.id,n])); baseEdges=new Map(data.edges.map(e=>[pairKey(e.source,e.target),e]));
    const floor=experimental?data.metadata.candidate_score_floor_exclusive:0.30;
    slider.min=String(floor);slider.max='1';slider.step=Math.abs(floor*100-Math.round(floor*100))<1e-9?'0.01':'any';slider.value=String(experimental?floor:0.60);
    $('datasetNotice').textContent=experimental?`Experimental: ${data.metadata.dataset}. Preprocessing: ${data.metadata.preprocessing_profile || data.metadata.scoring_parameters?.preprocessing_profile || 'wooster-centered-v1 (legacy)'}. Independently computed spectral relationships; MS-DIAL candidate labels are unconfirmed. GNPS parity not established. Cutoff filters the saved graph only (floor ${floor}); lower cutoffs require rescoring.`:'Synthetic demonstration: all features and weights are illustrative, not measured MS/MS relationships.';
    initGraph();updateView(true);$('exportBtn').disabled=false;slider.disabled=false;search.disabled=false;
  } catch(error) {
    if(sequence!==requestSequence) return;
    payload=null; activeProfile=null; $('datasetNotice').textContent=`Cannot load ${experimental?'experimental':'synthetic'} dataset: ${error.message}`;
    $('network').replaceChildren(elem('div','graph-loading','Dataset unavailable. Rebuild the experimental artifact or explicitly select Synthetic demo.'));
  }
}
slider.addEventListener('input',()=>{$('thresholdValue').textContent=thresholdText(slider.value);});
slider.addEventListener('change',()=>{updateView(false);showEmptyInspector();searchFeatures();});
search.addEventListener('input',searchFeatures); mode.addEventListener('change',loadMode); profileMode.addEventListener('change',loadMode);
$('clearComparison').addEventListener('click',()=>{selected=[];nextSlot=0;focusId=null;showEmptyInspector();updateView(false);});
$('resetViewBtn').addEventListener('click',()=>{if(cy&&cy.elements(':visible').length)cy.fit(cy.elements(':visible'),40);});
$('exportBtn').addEventListener('click',()=>{
  if(!payload) return;
  const params=new URLSearchParams({min_similarity:String(appliedThreshold)});
  if(isExperimental() && activeProfile) params.set('profile',activeProfile);
  window.location.href=`${isExperimental()?'/api/experimental/network/export':'/api/network/export'}?${params}`;
});
/* On-demand spectral comparison: selection-scoped, no graph mutation. */
let spectralContext=null, spectralSequence=0, spectralData=null, spectralRange=null, spectralPlot=null;
function syncSpectralPanel(){
  const ready=isExperimental() && selected.length===2 && selected.every(id=>nodesById.has(id));
  const key=ready?JSON.stringify([requestSequence,activeProfile,...selected]):null;
  if(key!==spectralContext){
    cancelSpectralGesture(); spectralContext=key; ++spectralSequence; spectralData=null; spectralPlot=null; spectralRange=null;
    $('spectralResult').hidden=true; $('spectralExport').disabled=true; $('spectralEvidence').replaceChildren();
    $('spectralMetrics').replaceChildren(); $('spectralRangeStatus').textContent=''; $('figureStatus').textContent='7.5 × 3.75 in figure. Labels are selected to avoid collisions; all evidence remains in JSON.';
    $('spectralStatus').textContent=ready && selected.every(id=>nodesById.get(id).has_msms)?
      'Choose Compare MS/MS in the inspector to calculate both cosine methods. First comparison loads the original source files.':
      'Both features must have available MS/MS spectra.';
  }
  $('spectralPanel').hidden=!ready;
  if(spectralData) updateSpectralStatus();
}
async function runSpectralComparison(){
  if(!spectralContext || !selected.every(id=>nodesById.get(id)?.has_msms)) return;
  cancelSpectralGesture(); const seq=++spectralSequence, context=spectralContext;
  spectralData=null; spectralPlot=null; $('spectralResult').hidden=true; $('spectralExport').disabled=true;
  $('spectralStatus').textContent='Calculating spectral comparison… Initial import may take longer than subsequent comparisons.';
  $('spectralPanel').scrollIntoView({block:'start',behavior:'smooth'});
  const params=new URLSearchParams({a:selected[0],b:selected[1],profile:activeProfile,revision:payload.metadata.comparison_revision,include_raw:'true'});
  try{
    const response=await fetch(`/api/experimental/compare?${params}`,{cache:'no-store'});
    const data=await response.json();
    if(seq!==spectralSequence || context!==spectralContext) return;
    if(!response.ok) throw new Error(typeof data.detail==='string'?data.detail:`HTTP ${response.status}`);
    if(data.comparison_revision!==payload.metadata.comparison_revision || data.a.id!==selected[0] || data.b.id!==selected[1]) throw new Error('Comparison does not match the active selection. Reload the network.');
    spectralData=data; $('spectralMethod').value=data.network.method; $('spectralView').value='processed';
    $('spectralResult').hidden=false; $('spectralExport').disabled=false; renderSpectralMetrics(); resetSpectralRange(); renderSpectralEvidence(); updateSpectralStatus();
  }catch(error){
    if(seq!==spectralSequence || context!==spectralContext) return;
    spectralData=null; spectralPlot=null; $('spectralResult').hidden=true; $('spectralExport').disabled=true;
    $('spectralStatus').textContent=`Cannot compare: ${error.message}`;
  }
}
function updateSpectralStatus(){
  const d=spectralData, n=d.network;
  const labels={retained:n.saved_edge_score<Number(appliedThreshold)?'Saved relationship; below current display cutoff.':'Retained relationship visible at current cutoff.',eligible_not_retained:'Meets saved candidate thresholds but is not retained in the saved graph.',below_both:'Below saved cosine and matched-peak requirements.',below_score:'Below saved cosine requirement.',below_matched_peaks:'Below saved matched-peak requirement.'};
  $('spectralStatus').textContent=`${d.preprocessing_profile} · ${labels[n.status]} Similarity does not establish chemical identity.`;
}
function renderSpectralMetrics(){
  const d=spectralData, box=$('spectralMetrics'); box.replaceChildren();
  for(const [label,value,note] of [
    ['Feature A (red)',d.a.id,`${number(d.a.precursor_mz,5)} m/z · ${d.a.processed_peak_count}/${d.a.raw_peak_count} retained peaks`],
    ['Feature B (blue)',d.b.id,`${number(d.b.precursor_mz,5)} m/z · ${d.b.processed_peak_count}/${d.b.raw_peak_count} retained peaks`],
    ['Standard cosine',number(d.results.cosine.score,5),`${d.results.cosine.matched_peaks} matched peaks`],
    ['Modified cosine',number(d.results.modified_cosine.score,5),`${d.results.modified_cosine.matched_peaks} matches · effective ${d.results.modified_cosine.effective_method}`],
    ['B − A precursor m/z',number(d.precursor_delta_b_minus_a_mz,5),'Signed precursor difference (m/z)']]){
    const item=elem('div','spectral-metric'); item.append(elem('small','',label),elem('strong','',value),elem('span','',note)); box.append(item);
  }
}
function spectrumSeries(s){ return SpectralFigure.series(s,$('spectralView').value); }
function fullSpectralRange(){ return SpectralFigure.fullRange([spectrumSeries(spectralData.a),spectrumSeries(spectralData.b)]); }
function setSpectralRange(lo,hi){
  if(!spectralData)return;
  const range=SpectralFigure.clampRange(lo,hi,fullSpectralRange());
  if(!range){$('spectralRangeStatus').textContent='Enter a valid increasing nonnegative m/z range within the spectrum.';return;}
  spectralRange=range; $('spectralMin').value=Number(range[0].toFixed(9)); $('spectralMax').value=Number(range[1].toFixed(9));
  $('spectralRangeStatus').textContent=''; scheduleSpectralDraw();
}
function resetSpectralRange(){
  cancelSpectralGesture(); if(!spectralData)return;
  setSpectralRange(...fullSpectralRange());
}
function renderSpectralEvidence(){
  if(!spectralData)return;
  const r=spectralData.results[$('spectralMethod').value], box=$('spectralEvidence'); box.replaceChildren();
  box.append(elem('h3','',`Matched fragment evidence · ${r.matched_peaks} pairs`),elem('p','',`Canonical source ${r.source} → target ${r.target}; signed shift and error refer to this direction. Effective method: ${r.effective_method}.`));
  if(!r.matches.length){box.append(elem('p','','No matched fragments for this method.'));return;}
  const table=elem('table','evidence-table'), head=elem('thead'), hr=elem('tr'), body=elem('tbody');
  for(const label of ['Source index','Source m/z','Target index','Target m/z','Shift (Da/e)','Error (Da/e)','Contribution']){const th=elem('th','',label);th.scope='col';hr.append(th);}
  head.append(hr);table.append(head);
  for(const m of r.matches){const row=elem('tr'); for(const v of [m.source_index,number(m.source_mz,5),m.target_index,number(m.target_mz,5),number(m.shift_da,5),number(m.mass_error_da,5),number(m.contribution,6)])row.append(elem('td','',v));body.append(row);}
  table.append(body);box.append(table);
}
function figureColors(){
  const style=getComputedStyle($('spectralCanvas')), color=name=>style.getPropertyValue(name).trim();
  return {background:color('--canvas'),text:color('--canvas-text'),grid:color('--canvas-border'),a:color('--viz-slot-a'),b:color('--viz-slot-b'),accent:color('--brand-blue')};
}
function figureScene(width,height,range,annotations='none',publication=false){
  return SpectralFigure.scene(spectralData,$('spectralView').value,$('spectralMethod').value,range,width,height,figureColors(),annotations,publication);
}
function drawSpectralPlot(){
  if(!spectralData || !spectralRange || $('spectralResult').hidden || $('spectralPanel').hidden)return;
  const canvas=$('spectralCanvas'), width=canvas.clientWidth, height=canvas.clientHeight;
  if(width<100 || height<100)return;
  const ratio=window.devicePixelRatio||1;canvas.width=Math.round(width*ratio);canvas.height=Math.round(height*ratio);
  const ctx=canvas.getContext('2d');if(!ctx)return;ctx.scale(canvas.width/width,canvas.height/height);
  const scene=figureScene(width,height,spectralRange);SpectralFigure.draw(ctx,scene);spectralPlot=scene.geometry;
}
let spectralFrame=0, spectralDrag=null;
function scheduleSpectralDraw(){if(!spectralFrame)spectralFrame=requestAnimationFrame(()=>{spectralFrame=0;drawSpectralPlot();});}
function cancelSpectralGesture(){
  if(spectralDrag){const id=spectralDrag.id;spectralDrag=null;const c=$('spectralCanvas');if(c.hasPointerCapture(id))c.releasePointerCapture(id);}
  $('spectralSelection').hidden=true;
}
function zoomSpectrum(factor,anchor){if(!spectralRange)return;const [lo,hi]=spectralRange;const pivot=anchor??(lo+hi)/2;setSpectralRange(pivot+(lo-pivot)*factor,pivot+(hi-pivot)*factor);}
function panSpectrum(fraction){if(!spectralRange)return;const [lo,hi]=spectralRange,delta=(hi-lo)*fraction;setSpectralRange(lo+delta,hi+delta);}
$('spectralMethod').addEventListener('change',()=>{cancelSpectralGesture();renderSpectralEvidence();scheduleSpectralDraw();});
$('spectralView').addEventListener('change',resetSpectralRange);
$('spectralGesture').addEventListener('change',()=>{cancelSpectralGesture();$('spectralCanvas').classList.toggle('pan-mode',$('spectralGesture').value==='pan');});
$('spectralReset').addEventListener('click',resetSpectralRange);
$('spectralZoomIn').addEventListener('click',()=>zoomSpectrum(.5));$('spectralZoomOut').addEventListener('click',()=>zoomSpectrum(2));
$('spectralPanLeft').addEventListener('click',()=>panSpectrum(-.25));$('spectralPanRight').addEventListener('click',()=>panSpectrum(.25));
$('spectralZoom').addEventListener('click',()=>{
  cancelSpectralGesture(); if(!spectralData)return;const lo=$('spectralMin').valueAsNumber,hi=$('spectralMax').valueAsNumber;
  if(!Number.isFinite(lo)||!Number.isFinite(hi)||lo<0||hi<=lo){$('spectralRangeStatus').textContent='Enter a valid increasing nonnegative m/z range.';return;}
  setSpectralRange(lo,hi);
});
const plotCanvas=$('spectralCanvas');
function plotX(event){return event.clientX-plotCanvas.getBoundingClientRect().left;}
plotCanvas.addEventListener('pointerdown',event=>{
  if(!spectralData||!spectralPlot||!spectralRange||event.button!==0||!event.isPrimary)return;
  if(spectralFrame)drawSpectralPlot();
  const p=spectralPlot,x=plotX(event);if(x<p.left||x>p.right)return;
  cancelSpectralGesture();spectralDrag={id:event.pointerId,x,range:[...spectralRange],geometry:p,context:spectralContext,sequence:spectralSequence,mode:$('spectralGesture').value};
  plotCanvas.setPointerCapture(event.pointerId);
});
plotCanvas.addEventListener('pointermove',event=>{
  const d=spectralDrag;if(!d||d.id!==event.pointerId)return;
  const p=d.geometry,x=Math.max(p.left,Math.min(p.right,plotX(event)));
  if(d.mode==='pan'){const delta=(d.x-x)/(p.right-p.left)*(d.range[1]-d.range[0]);setSpectralRange(d.range[0]+delta,d.range[1]+delta);}
  else {const box=$('spectralSelection');box.hidden=false;box.style.left=`${Math.min(d.x,x)}px`;box.style.width=`${Math.abs(d.x-x)}px`;box.style.height=`${plotCanvas.clientHeight}px`;}
});
plotCanvas.addEventListener('pointerup',event=>{
  const d=spectralDrag;if(!d||d.id!==event.pointerId)return;
  const p=d.geometry,x=Math.max(p.left,Math.min(p.right,plotX(event)));cancelSpectralGesture();
  if(d.mode==='zoom'&&d.context===spectralContext&&d.sequence===spectralSequence&&Math.abs(x-d.x)>=5){
    const m=px=>d.range[0]+(px-p.left)/(p.right-p.left)*(d.range[1]-d.range[0]);setSpectralRange(m(Math.min(x,d.x)),m(Math.max(x,d.x)));
  }
});
plotCanvas.addEventListener('pointercancel',cancelSpectralGesture);plotCanvas.addEventListener('lostpointercapture',cancelSpectralGesture);
plotCanvas.addEventListener('dblclick',resetSpectralRange);
plotCanvas.addEventListener('wheel',event=>{
  if(!event.ctrlKey||!spectralPlot||!spectralRange||!spectralData)return;
  const p=spectralPlot,x=plotX(event);if(x<p.left||x>p.right)return;
  event.preventDefault();cancelSpectralGesture();const [lo,hi]=spectralRange;zoomSpectrum(Math.exp(Math.max(-1,Math.min(1,event.deltaY*(event.deltaMode===1?.04:.002)))),lo+(x-p.left)/(p.right-p.left)*(hi-lo));
},{passive:false});
$('spectralCanvas').addEventListener('mousemove',event=>{
  if(!spectralPlot||spectralDrag)return;const r=$('spectralCanvas').getBoundingClientRect(),p=spectralPlot,px=event.clientX-r.left;
  if(px<p.left||px>p.right)return;
  const side=event.clientY-r.top>p.mid?1:0,s=p.series[side],mass=p.lo+(px-p.left)/(p.right-p.left)*(p.hi-p.lo);
  let l=0,h=s.mz.length;while(l<h){const mid=(l+h)>>1;if(s.mz[mid]<mass)l=mid+1;else h=mid;}
  const indices=[l-1,l].filter(i=>i>=0&&i<s.mz.length&&s.mz[i]>=p.lo&&s.mz[i]<=p.hi).sort((a,b)=>Math.abs(s.mz[a]-mass)-Math.abs(s.mz[b]-mass));
  if(!indices.length||Math.abs(s.mz[indices[0]]-mass)>(p.hi-p.lo)*8/(p.right-p.left)){ $('spectralHover').textContent='Move closer to a peak.';return; }
  const i=indices[0];$('spectralHover').textContent=`${side?'B':'A'} · raw index ${s.indices?s.indices[i]:i} · m/z ${number(s.mz[i],5)} · intensity ${number(s.intensity[i],3)} · ${number(100*(s.intensity[i]/s.base),2)}%`;
});
$('spectralCanvas').addEventListener('mouseleave',()=>{$('spectralHover').textContent='Hover over a peak to inspect its m/z and intensity.';});
window.addEventListener('resize',scheduleSpectralDraw);
if(typeof ResizeObserver!=='undefined')new ResizeObserver(scheduleSpectralDraw).observe($('spectralCanvas'));
function publicationScene(){return figureScene(900,450,$('figureExtent').value==='full'?fullSpectralRange():spectralRange,$('figureAnnotations').value,true);}
function figureFilename(){return `wooster-${spectralData.a.id}-${spectralData.b.id}-${spectralData.preprocessing_profile}-${$('spectralView').value}-${$('spectralMethod').value}`.replace(/[^a-zA-Z0-9._-]/g,'_');}
$('figurePng').addEventListener('click',async()=>{
  if(!spectralData||!spectralRange)return;const name=figureFilename(),scene=publicationScene(),dpi=Number($('figureDpi').value),sequence=spectralSequence;
  $('figurePng').disabled=true;$('figureStatus').textContent='Rendering annotated figure…';
  try{const blob=await SpectralFigure.png(scene,dpi);if(sequence!==spectralSequence)return;const url=URL.createObjectURL(blob),a=elem('a');a.href=url;a.download=name+'.png';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);$('figureStatus').textContent=`PNG exported: ${7.5*dpi} × ${3.75*dpi} px · ${dpi} DPI · ${scene.labelCount} peak labels.`;}
  catch(error){if(sequence===spectralSequence)$('figureStatus').textContent=`Figure export failed: ${error.message}`;}finally{$('figurePng').disabled=false;}
});
$('figurePdf').addEventListener('click',()=>{
  if(!spectralData||!spectralRange)return;try{SpectralFigure.printFigure(publicationScene(),figureFilename());$('figureStatus').textContent='Print figure opened. Choose Save as PDF at 100% scale and disable browser headers/footers.';}catch(error){$('figureStatus').textContent=`PDF preview failed: ${error.message}`;}
});
$('spectralExport').addEventListener('click',()=>{
  if(!spectralData)return;
  const blob=new Blob([JSON.stringify({...spectralData,display_context:{min_similarity:appliedThreshold,method:$('spectralMethod').value,spectrum_view:$('spectralView').value,mz_range:spectralRange}},null,2)],{type:'application/json'});
  const url=URL.createObjectURL(blob),link=elem('a');link.href=url;link.download='wooster-spectral-comparison.json';document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
});
(async()=>{
  try {
    const r=await fetch('/api/experimental/profiles',{cache:'no-store'});
    if(!r.ok) throw new Error(`HTTP ${r.status}`);
    const catalog=await r.json();
    profileMode.replaceChildren();
    for(const item of catalog.profiles){
      const option=elem('option','',item.label+(item.available?'':' — not built'));
      option.value=item.id; option.disabled=!item.available && item.id!==catalog.default_profile;
      profileMode.append(option);
    }
    if(catalog.default_profile) profileMode.value=catalog.default_profile;
    else { const option=elem('option','','No saved profile available'); option.value=''; profileMode.prepend(option); profileMode.value=''; }
    catalogReady=true;
    mode.value=catalog.default_profile?'experimental':'synthetic';
    mode.disabled=false;
    loadMode();
  } catch(error){
    mode.disabled=false; mode.value='experimental';
    profileMode.replaceChildren(); profileMode.append(elem('option','','Profile catalog unavailable'));
    profileMode.value=''; profileMode.disabled=true;
    $('datasetBadge').textContent='● EXPERIMENTAL';
    $('datasetNotice').textContent=`Cannot discover saved profiles: ${error.message}. Reload or explicitly select Synthetic demo.`;
    $('network').replaceChildren(elem('div','graph-loading','Profile catalog unavailable.'));
    $('exportBtn').disabled=true; slider.disabled=true; search.disabled=true;
  }
})();
