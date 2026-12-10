"use strict";
function library(){
"use strict";
const bit = i => 1n << BigInt(i);
const high = x => x.toString(2).length-1;
function assert(ok,msg="assertion"){if(!ok)throw Error(msg)}
class Basis {
 constructor(){this.p=new Map();this.order=[]}
 reduce(x,t=0n){for(const i of this.order)if(x&bit(i)){const [v,w]=this.p.get(i);x^=v;t^=w}return [x,t]}
 add(x,t=0n){const [v,w]=this.reduce(x,t);if(!v)return [false,w];const i=high(v);this.p.set(i,[v,w]);this.order.push(i);this.order.sort((a,b)=>b-a);return [true,w]}
 get rank(){return this.p.size}
}
function parity(x){let z=0;while(x){x&=x-1n;z^=1}return z}
function hist(g){const m=new Map();for(const x of g)m.set(x,(m.get(x)||0)+1);return m}
function periods(g){const m=hist(g),a=g[0],p=new Basis(),out=[];for(const b of m.keys()){const h=a^b;if(!h||!p.reduce(h)[0])continue;let ok=true;for(const [x,n] of m)if(m.get(x^h)!==n){ok=false;break}if(ok){p.add(h);out.push(h)}}return out}
function geometry(groups,target){
 if(groups.some(g=>!g.length))return {impossible:true};
 const base=groups.map(g=>g[0]);let t=target;for(const a of base)t^=a;
 const full=new Basis(),H=new Basis(),directions=[];
 for(let i=0;i<groups.length;i++){
  const g=groups[i];for(const x of g)full.add(x^base[i]);
  for(const h of periods(g)){const id=directions.length;if(H.add(h,bit(id))[0])directions.push([i,h])}
 }
 if(full.reduce(t)[0])return {impossible:true,rank:full.rank,h:H.rank};
 const Q=new Basis();
 const projected=groups.map((g,i)=>g.map(x=>H.reduce(x^base[i])[0]));
 for(const g of projected)for(const x of g)Q.add(x,bit(Q.rank));
 const coord=x=>{const [r,v]=Q.reduce(x);assert(!r);return v};
 const qgroups=projected.map(g=>g.map(coord)),qt=coord(H.reduce(t)[0]);
 assert(Q.rank+H.rank===full.rank);
 return {rank:full.rank,h:H.rank,r:Q.rank,qgroups,qt,H,directions};
}
function walsh(groups,target,r){
 let sum=0n;const hs=groups.map(g=>[...hist(g)]);
 for(let u=0n;u<bit(r);u++){
  let v=parity(u&target)?-1n:1n;
  for(const g of hs){let a=0;for(const [x,n] of g)a+=parity(u&x)?-n:n;v*=BigInt(a);if(!v)break}
  sum+=v;
 }
 const den=bit(r);assert(sum>=0n&&sum%den===0n,"invalid Walsh count");return sum/den;
}
function solve(groups,target,{cap=16,witness=true}={}){
 const z=geometry(groups,target);if(z.impossible)return {status:"ok",count:0n,rank:z.rank,h:z.h};
 const {rank,h,r,qgroups,qt,H,directions}=z;
 if(r>cap)return {status:"limit",rank,h,r};
 const total=walsh(qgroups,qt,r),den=bit(h);assert(total%den===0n,"nonintegral quotient");
 const count=total/den;let indices=null;
 if(count&&witness){
  // Prefix self-reduction takes place entirely in the compressed quotient.
  let t=qt;indices=[];
  for(let i=0;i<groups.length;i++){
   let found=-1;const seen=new Set();
   for(let j=0;j<groups[i].length;j++){const v=qgroups[i][j];if(seen.has(v))continue;seen.add(v);
    if(walsh(qgroups.slice(i+1),t^v,r)>0n){found=j;t^=v;break}}
   assert(found>=0);indices.push(found)
  }
  assert(!t);
  let residual=target;for(let i=0;i<groups.length;i++)residual^=groups[i][indices[i]];
  const [outside,tag]=H.reduce(residual);assert(!outside);
  // A local period permutes that group's multiset, so each lift exists.
  for(let j=0;j<directions.length;j++)if(tag&bit(j)){
   const [i,v]=directions[j],x=groups[i][indices[i]]^v;
   indices[i]=groups[i].indexOf(x);assert(indices[i]>=0)
  }
  let check=0n;for(let i=0;i<groups.length;i++)check^=groups[i][indices[i]];assert(check===target);
 }
 return {status:"ok",count,indices,rank,h,r};
}
// Four-partite hypergraph, b requirements in each part; rows are placements.
function partitions(b,rows){
 const parts=Array.from({length:4},()=>Array.from({length:b},()=>[]));
 for(let i=0;i<rows.length;i++){assert(rows[i].length===4);for(let p=0;p<4;p++){const j=rows[i][p];assert(Number.isInteger(j)&&j>=0&&j<b);parts[p][j].push(i)}}
 return parts;
}
function singles(b,rows){
 let rr=rows.slice();
 while(true){const ps=partitions(b,rr),kill=new Set();for(const g of ps.flat()){
  if(!g.length)return null;
  if(g.length===1){const i=g[0];for(let p=0;p<4;p++)for(const j of ps[p][rr[i][p]])if(i!==j)kill.add(j)}
 }
 if(!kill.size)return rr;rr=rr.filter((_,i)=>!kill.has(i))}
}
function encode(b,rows,part=0){
 const ps=partitions(b,rows),chosen=ps[part],all=ps.flat(),B=new Basis(),checks=[];
 if(all.some(g=>!g.length))return {impossible:true};
 const mask=g=>g.reduce((a,i)=>a^bit(i),0n);
 for(const g of chosen)assert(B.add(mask(g),1n)[0]);
 for(const g of all){const [ok,rhs]=B.add(mask(g),1n);if(ok)checks.push(g);else if(rhs)return {impossible:true}}
 const cols=rows.map(()=>0n);for(let j=0;j<checks.length;j++)for(const i of checks[j])cols[i]^=bit(j);
 const groups=chosen.map(g=>g.map(i=>cols[i])),target=bit(checks.length)-1n;
 return {groups,target,chosen,d:rows.length-B.rank,c:checks.length,m:rows.length};
}
function cover(b,rows,cap=16,witness=true){
 const rr=singles(b,rows);if(rr===null)return {status:"ok",count:0n};
 let best=null,options=[];
 for(let p=0;p<4;p++){const e=encode(b,rr,p);if(e.impossible)return {status:"ok",count:0n};const z=geometry(e.groups,e.target);if(z.impossible)return {status:"ok",count:0n};
  assert(z.rank===e.c);const a={...e,...z,part:p};options.push({part:p,c:a.c,h:a.h,r:a.r});
  if(!best||a.r<best.r)best=a;
 }
 const a=solve(best.groups,best.target,{cap,witness});
 let selected=null;if(a.indices){selected=a.indices.map((j,i)=>rr[best.chosen[i][j]]);for(let p=0;p<4;p++)assert(new Set(selected.map(x=>x[p])).size===b)}
 return {...a,selected,d:best.d,c:best.c,m:best.m,part:best.part,options};
}
function sudoku(s){
 const n=Math.sqrt(Math.sqrt(s.length)),w=n*n;assert(Number.isInteger(n)&&n>=1);
 const grid=[...s].map(x=>x==="."||x==="0"?0:Number(x));assert(grid.every(x=>Number.isInteger(x)&&x>=0&&x<=w));
 const box=(r,c)=>Math.floor(r/n)*n+Math.floor(c/n);
 const seen=Array.from({length:3},()=>new Set());
 for(let i=0;i<s.length;i++)if(grid[i]){const r=Math.floor(i/w),c=i%w,k=grid[i];for(const [p,v] of [[0,r],[1,c],[2,box(r,c)]]){const z=v*w+k-1;if(seen[p].has(z))return null;seen[p].add(z)}}
 const ids=[...Array(3)].map((_,p)=>{const a=new Map();for(let i=0;i<w*w;i++)if(!seen[p].has(i))a.set(i,a.size);return a});
 const rows=[];let b=0;
 for(let i=0;i<s.length;i++)if(!grid[i]){const r=Math.floor(i/w),c=i%w;for(let k=1;k<=w;k++){const a=ids[0].get(r*w+k-1),d=ids[1].get(c*w+k-1),e=ids[2].get(box(r,c)*w+k-1);if(a!==undefined&&d!==undefined&&e!==undefined)rows.push([b,a,d,e])}b++}
 return {b,rows};
}
function selftest(){
 let seed=8122026;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
 function brute(g,t,i=0){if(i===g.length)return t===0n?1n:0n;return g[i].reduce((a,x)=>a+brute(g,t^x,i+1),0n)}
 let improved=0;
 for(let k=0;k<2000;k++){
  const r=1+rnd(7),g=Array.from({length:1+rnd(5)},()=>Array.from({length:1+rnd(5)},()=>BigInt(rnd(2**r))));const t=BigInt(rnd(2**r));
  const x=solve(g,t,{cap:8});assert(x.status==="ok"&&x.count===brute(g,t));if(x.h>0)improved++;
 }
 function bruteCover(b,rows){const ps=partitions(b,rows);let c=0n;function rec(i,used){if(i===b){c++;return}for(const j of ps[0][i]){const x=rows[j];if([1,2,3].some(p=>used[p-1]&bit(x[p])))continue;rec(i+1,used.map((u,p)=>u|bit(x[p+1])))}}rec(0,[0n,0n,0n]);return c}
 for(let k=0;k<500;k++){
  const b=1+rnd(4),rows=[];for(let j=0;j<1+rnd(20);j++)rows.push(Array.from({length:4},()=>rnd(b)));
  const x=cover(b,rows,16);assert(x.status==="ok"&&x.count===bruteCover(b,rows));
 }
 // Nonlinear six-choice groups: private translations plus shared ternary constraint.
 const n=128,a=bit(n),b=bit(n+1),g=Array.from({length:n},(_,i)=>[0n,a,b,bit(i),bit(i)^a,bit(i)^b]);
 const start=Date.now(),x=solve(g,0n,{cap:2});assert(x.count===(3n**BigInt(n)+3n)/4n&&x.h===128&&x.r===2);
 const hidden={groups:n,rank:x.rank,periods:x.h,quotient:x.r,characters:2**x.r,milliseconds:Date.now()-start,count:String(x.count)};
 return {randomSyndromes:2000,withPeriods:improved,randomCovers:500,hidden};
}
return {geometry,solve,encode,cover,sudoku,selftest,singles,partitions};
}
const api=library();
module.exports=api;
if(require.main===module)console.log(JSON.stringify(api.selftest(),null,2));
