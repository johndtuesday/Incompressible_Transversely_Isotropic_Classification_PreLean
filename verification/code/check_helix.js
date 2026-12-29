// Optional Node check. A small mock document calls the same handlers as the offline figure.
const fs=require('node:fs'), path=require('node:path'),assert=require('node:assert/strict'),vm=require('node:vm');
const html=fs.readFileSync(path.join(__dirname,'..','offline/Helices.html'),'utf8');
const eles={};
for (const [,id] of html.matchAll(/ id="([^"]+)"/g)){
  eles[id]={id,addEventListener(ev,f){this[ev]=f;}};
}
for (const [,id,num] of html.matchAll(/id="(\w+)" type="range"[^>]*value="(-?\d+)"/g))eles[id].value=num;
const sandbox={document:{getElementById:id=>eles[id]}};
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],sandbox);
const initial=eles.left.innerHTML;
const gold=tag=>tag.match(/<path d="([^"]+)" [^>]*stroke="#a66a11"/)[1];
let n=0;
for(const R of [10,20,40])for(const H of [-60,-8,0,42,60])for(const D of [8,38,48])for(const E of [-10,0,23,80]){
  for (let [key,val] of Object.entries({R,H,D,E}))eles[key].value=val;
  eles.D.input();
  const [l,r]=[eles.left.innerHTML,eles.right.innerHTML];
  assert.equal(gold(l),gold(r));
  assert.equal(l===r,H===0);
  assert.equal(eles.message.textContent.length>0,H===0);
  for(const side of [l,r]){
    assert(!/NaN|undefined|Infinity/.test(side));
    assert.equal([...side.matchAll(/<circle /g)].length,3);
    for(const [,x,y] of side.matchAll(/(?:M|L)([-.\d]+),([-.\d]+)/g)){
       assert(+x>=0 && +x<=500 && +y>=0 && +y<=315);
    }
  }
  for(const [tag,power] of [[eles.lstat,2],[eles.rstat,0]]){
    const rises=[...tag.innerHTML.matchAll(/<b>([-.\d]+) mm/g)].map(m=>Number(m[1]));
    assert.equal(rises.length,2);
    [-1,1].forEach((sgn,k)=>assert(Math.abs(rises[k]-H*(1+sgn*D/100)**power)<.050001));
  }
  n++;
}
eles.reset.onclick();
assert.equal(eles.left.innerHTML,initial);
console.log(n+' settings. Common fiber, circle limit, rises, bounds, reset passed.');
if (process.argv[2])for(const side of ['left','right']){
  fs.writeFileSync(path.join(process.argv[2],side+'.svg'),'<svg xmlns="http://www.w3.org/2000/svg" width="500" height="315" viewBox="0 0 500 315">'+eles[side].innerHTML+'</svg>');
}
