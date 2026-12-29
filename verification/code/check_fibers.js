// Node test of the actual offline viewer logic. Optional raster output uses @napi-rs/canvas.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict'),vm=require('node:vm');
const src=fs.readFileSync(path.join(__dirname,'..','offline/Fibers.html'),'utf8');
const el={},btn=[],out=process.argv[2];
for(const [,id] of src.matchAll(/ id="([^"]+)"/g))el[id]={};
for(const [,key] of src.matchAll(/ data-key="([^"]+)"/g))btn.push({dataset:{key},setAttribute(k,v){this[k]=v}});
el.unit.checked=true;el.layer.value=64;el.spin.value=0;
let cb,points=0,limit=0;
function record(x,y){assert(Number.isFinite(x)&&Number.isFinite(y));limit=Math.max(limit,Math.abs(x-205),Math.abs(y-195));points++}
const simple={scale(){},beginPath(){},lineTo:record,moveTo:record,arc:record,fill(){},stroke(){},fillText(){},clip(){},save(){},restore(){},drawImage(){},
  createImageData(w,h){return {data:new Uint8ClampedArray(w*h*4)}},putImageData(){}};
function canvas(){return out?require('@napi-rs/canvas').createCanvas(410,390):{getContext:()=>simple}}
const ids=['base','cut','space'];
for(const id of ids)el[id]=Object.assign(canvas(),{clientWidth:410,clientHeight:390});
const sandbox={atob,Math,devicePixelRatio:1,document:{getElementById:k=>el[k],querySelectorAll:()=>btn,createElement:canvas},
 window:{addEventListener(){}},setInterval(fn){cb=fn;return 1},clearInterval(){cb=null}};
vm.runInNewContext(src.match(/<script>([\s\S]*?)<\/script>/)[1],sandbox);
assert(el.values.textContent.includes('6.09'));assert(el.result.textContent.includes('1.732'));
assert.equal(btn.length,4);
for(const [j,b] of btn.entries()){
 b.onclick();assert.equal(b['aria-pressed'],'true');
 for(const i of [0,16,32,48,64]){
   el.spin.value=0;el.layer.value=String(i);el.layer.oninput();
   assert(!el.result.textContent.includes('NaN'));
   if(j===1&&i===32)assert(el.result.textContent.includes('0.690, 0.557'));
   if(j===0&&i===64)assert(el.result.textContent.includes('1.292'));
   if(out&&i===64&&j<2)for(const id of ids)fs.writeFileSync(path.join(out,j+id+'.png'),el[id].toBuffer('image/png'));
 }
 el.unit.checked=false;el.unit.onchange();el.unit.checked=true;el.unit.onchange();if(out)continue;
 assert.equal(el.level.textContent,j===1?'10.00':'1.60');
 el.play.onclick();for(let i=0;i<64;i++){el.spin.value=-180+Math.round(360*i/64);cb()}
 assert.equal(cb,null)
}
el.reset.onclick();assert(el.values.textContent.includes('6.09'));assert.equal(el.spin.value,0);
if(!out){assert(points>10000);assert(limit<=209);console.log('All four data sets, 65 cuts, crossing coordinates, rotation, playback and reset passed.')}
