// Exercise all four constructions through the same handlers that drive the viewer.
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync(path.join(__dirname,'..','offline/Three.html'),'utf8');
const e={},btn=[];
for(const [,id] of html.matchAll(/ id="([^"]+)"/g)) e[id]={style:{}};
for(const [,m] of html.matchAll(/ data-m="(\d+)"/g))btn.push({dataset:{m},setAttribute(k,v){this[k]=v}});
assert.equal(btn.length,4);
const app={document:{getElementById:id=>e[id],querySelectorAll:s=>s==='[data-m]'?btn:[]}};
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],app);
const start=e.art.innerHTML;
let n=0;
for(let k=0;k<4;k++){
 btn[k].onclick();
 assert.equal(btn[k]['aria-pressed'],'true');
 assert.equal(e.second.style.display,k<2?'block':'none');
 if(process.argv[2])fs.writeFileSync(path.join(process.argv[2],'view'+k+'.svg'),'<svg width="560" height="394" xmlns="http://www.w3.org/2000/svg">'+e.art.innerHTML+'</svg>');
 for(let a=+e.par.min;a<=+e.par.max;a++){
  e.par.value=a;e.par.oninput();n++;
  const g=e.art.innerHTML,law=e.law.textContent,f=x=>x.toFixed(3),t=a*Math.PI/180;
  assert(g.includes('<path')&&g.includes('#a36308')&&!/NaN|Infinity|undefined/.test(g+law+e.detail.textContent));
  assert.equal(e.count.textContent[0],(k<2&&a===0)?'5':'3');
  if(k<2){
   assert(law.endsWith(f(t/(k?Math.log(1.5):2))));
   assert.equal((g.match(/<circle /g)||[]).length,5);
   assert(g.includes('>'+(-35+4*a)+'°<'));
   for(let i=0;i<5;i++)assert(g.includes('cx="'+(52+55*((k?2*1.5**i:2+2*i)-2))+'"'));
  }else if(k===2){
   if(Math.abs(a)===90)assert(law.includes('circle'));
   else assert(law.includes(f(Math.tan(t))+' rad'));
   assert(e.detail.textContent.includes(f(Math.cos(2*t)*Math.log(2))));
  }else{
   const h=2*Math.PI*Math.tan(t);
   assert(law.includes(f(h)+'. On')&&law.endsWith(f(2*h)+'.'));
  }
 }
 e.limit.onclick();assert.equal(+e.par.value,k===2?90:0);
 assert.equal(e.count.textContent[0],k<2?'5':'3');
 if(k>=2)assert(/circle/i.test(e.detail.textContent));
 if(k<2){e.aux.value=40;e.aux.oninput();assert(e.art.innerHTML.includes('>40°<'))}
}
e.reset.onclick();assert.equal(e.art.innerHTML,start);
console.log(n,'settings passed, including both signs, zero turn, circular limits and reset.');
