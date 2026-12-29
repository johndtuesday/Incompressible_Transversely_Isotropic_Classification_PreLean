// Optional offline test of the Article Figure 52 viewer, including its actual handlers.
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync(path.join(__dirname,'..','offline/Bisectors.html'),'utf8');
const e={};
for(const [,id] of html.matchAll(/ id="([^"]+)"/g))
 e[id]={addEventListener(k,f){this[k]=f},setAttribute(k,v){this[k]=v},checked:true};
for(const [,id,num] of html.matchAll(/id="(\w+)" type="range"[^>]*value="(-?\d+)"/g))e[id].value=num;
const app={document:{getElementById:id=>e[id]}};
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],app);
const right=e.drawing.innerHTML;
e.left.click();assert.notEqual(e.drawing.innerHTML,right);
e.right.click();assert.equal(e.drawing.innerHTML,right);
e.flat.click();assert.equal(e.bend.textContent,"0.000");assert.equal(e.spread.textContent,"0.000");
e.lines.checked=false;e.lines.input();assert(e.key.hidden&&!e.drawing.innerHTML.includes('#435991'));
let maxX=0,maxY=0,min=1,err=0,cnt=0;
for(const k of [-.42,-.37,0,.42])for(const m of [-.52,0,.52])for(const n of [-.24,0,.24]){
 const q=app.integrate(k,m,n);
 const {X,Y,H,L,M,mid}=q;
 const svg=app.scene(q,true);
 assert(!/NaN|Infinity|tolerance/.test(svg));
 assert(svg.includes('#aa680c') && svg.includes('295.00,265.00'));
 err=Math.max(err,q.mismatch);min=Math.min(min,q.min);
 assert.equal(X[mid],0);assert.equal(Y[mid],0);assert.equal(H[mid],0);
 for(let i=0;i<X.length;i++){
  if(i>=L)assert(H[i]<H[i-L]);
  if(i%L)assert(H[i]>H[i-1]);
  maxX=Math.max(maxX,Math.abs(X[i]));maxY=Math.max(maxY,Math.abs(Y[i]));
  const u=(Math.floor(i/L)-M)*.78/M,v=(i%L-M)*.78/M;
  if(k===0 && n===0 && m!==0){
   assert(Math.abs(X[i]-((u+1/m)*Math.cos(m*v)-1/m))<1e-8);
   assert(Math.abs(Y[i]-(u+1/m)*Math.sin(m*v))<1e-8);
   assert(Math.abs(H[i]-((1-Math.exp(-m*v))/m-u*Math.exp(-m*v)))<1e-8);
  }
 }
 cnt++;
}
console.log(cnt,'samples, minimum metric factor',min,'maximum path mismatch',err,'extents',maxX,maxY);
assert(maxX*197<291&&maxY*197<261);
assert(err<1e-6 && min>0);
