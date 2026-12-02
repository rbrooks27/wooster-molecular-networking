/* Run with: node --test tests/browser/spectral-figure.test.cjs */
const test=require('node:test'),assert=require('node:assert/strict');
const F=require('../../app/static/spectral-figure.js');
const colors={background:'white',text:'black',grid:'gray',a:'red',b:'blue',accent:'blue'};
function fixture(){
 const record=(id,mz)=>({id,precursor_mz:400,raw:{mz,intensity:[10,100,50],base_peak_intensity:100},processed:mz.slice(0,2).map((v,i)=>({mz:v,raw_index:i,intensity:[10,100][i]}))});
 const result={source:'1',target:'2',score:.8,matched_peaks:1,effective_method:'modified_cosine',matches:[{source_index:1,target_index:1,shift_da:8}]};
 return {a:record('2',[108,128,148]),b:record('1',[100,120,140]),preprocessing_profile:'fixed',results:{modified_cosine:result}};
}
test('range bounds, minimum width, and inclusive binary search',()=>{
 assert.deepEqual(F.clampRange(-10,20,[0,100]),[0,30]);assert.deepEqual(F.clampRange(95,115,[0,100]),[80,100]);assert.deepEqual(F.clampRange(-100,200,[0,100]),[0,100]);assert.equal(F.clampRange(5,5,[0,100]),null);assert.equal(F.clampRange(NaN,2,[0,100]),null);assert.ok(F.clampRange(10,10+1e-10,[0,100])[1]-10>1e-7);assert.equal(F.lowerBound([1,2,2,3],2),1);assert.equal(F.lowerBound([1,2,2,3],2,true),3);
});
test('zoom does not change base peak, scores or observed masses',()=>{
 const d=fixture(),before=JSON.stringify(d),s=F.scene(d,'raw','modified_cosine',[107,109],900,450,colors,'none',true);
 assert.equal(s.geometry.series[0].base,100);assert.equal(s.geometry.series[0].mz[0],108);assert.equal(JSON.stringify(d),before);
 const stick=s.commands.find(c=>c.type==='lines'&&c.stroke==='red'&&c.alpha===.65).segments[0];assert.equal(stick[1]-stick[3],9); // 10% of full 90px half-height
});
test('reversed A/B uses canonical raw indices for dashed shifted matches',()=>{
 const d=fixture(),s=F.scene(d,'processed','modified_cosine',[0,160],900,450,colors,'matched',true);
 assert.equal(s.labelCount,2);assert.equal(s.eligibleLabelCount,2);
 assert.ok(s.commands.some(c=>c.type==='text'&&c.value==='128.00000'));assert.ok(s.commands.some(c=>c.type==='text'&&c.value==='120.00000'));
 const shifted=s.commands.filter(c=>c.type==='lines'&&c.dash.join(',')==='4,3');assert.equal(shifted.length,2);assert.equal(shifted[0].segments.length,1);assert.equal(shifted[1].segments.length,1);
 assert.ok(shifted[0].segments[0][3]<s.geometry.mid);assert.ok(shifted[1].segments[0][3]>s.geometry.mid);
});
test('close mass range produces distinct tick labels',()=>{
 const s=F.scene(fixture(),'raw','modified_cosine',[119.999,120.001],900,450,colors);
 const ticks=s.commands.filter(c=>c.type==='text'&&c.y===s.height-48+16).map(c=>c.value);
 assert.ok(ticks.length>2);assert.equal(ticks.length,new Set(ticks).size);
});
test('PNG density replaces previous metadata and writes pHYs',async()=>{
 // Tiny valid PNG; density routine must keep original non-pHYs chunks.
 const png=Buffer.from('iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mP8/x8AAwMCAO+jrWQAAAAASUVORK5CYII=','base64');
 const one=Buffer.from(await F.pngDensity(png,300).arrayBuffer()),two=Buffer.from(await F.pngDensity(one,600).arrayBuffer());
 const i=two.indexOf('pHYs');assert.ok(i>0);assert.equal(two.indexOf('pHYs',i+4),-1);assert.equal(two.readUInt32BE(i+4),23622);assert.equal(two.readUInt32BE(i+8),23622);assert.equal(two[i+12],1);
});
