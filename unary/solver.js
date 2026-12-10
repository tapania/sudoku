"use strict";
function research(){
"use strict";
const bit=i=>1n<<BigInt(i), high=x=>x.toString(2).length-1;
function check(v,m="assert"){if(!v)throw Error(m)}
function insert(p,x){while(x>1n){const h=high(x);if(p.has(h))x^=p.get(h);else{p.set(h,x);return true}}return x===0n}
function rank(fs){const p=new Map();for(let x of fs)insert(p,x&~1n);return p.size}
function feasible(fs){const p=new Map();return fs.every(x=>insert(p,x))}
function affine(n,groups,fixed){
 const p=new Map();for(const g of groups){let x=1n;for(const j of g)x^=bit(j+1);if(!insert(p,x))return null}
 for(const [j,v] of fixed)if(!insert(p,bit(j+1)^BigInt(v)))return null;
 const f=[];for(let i=0;i<n;i++){let x=p.get(i+1);if(x===undefined){f.push(bit(i+1));continue}
 x^=bit(i+1);let a=x&1n;x^=a;while(x){const h=high(x);a^=f[h-1];x^=bit(h)}f.push(a)}
 return {f,d:n-p.size};
}
function force(fixed,j,v){if(fixed.has(j)&&fixed.get(j)!==v)return false;fixed.set(j,v);return true}
const unit=(g,j)=>g.map(i=>[i,Number(i===j)]);
const equations=(f,g,j)=>g.map(i=>f[i]^BigInt(i===j));
function closure(n,groups,fixed,info){
 while(true){
  const a=affine(n,groups,fixed);if(!a)return null;
  let changed=false;
  for(const g of groups){
   const live=g.filter(j=>a.f[j]!==0n);if(!live.length)return null;
   if(rank(live.map(j=>a.f[j]))===live.length-1)continue;
   let good=0;
   for(const j of live){
    if(feasible(equations(a.f,live,j)))good++;
    else {if(!force(fixed,j,0))return null;changed=true;info.support++}
   }
   if(!good)return null;
  }
  if(!changed)return a;
 }
}
function activeGroups(f,groups){
 const out=[],seen=new Set();
 for(const g of groups){
  const live=g.filter(j=>f[j]!==0n);if(live.length<=2)continue;
  check(rank(live.map(j=>f[j]))===live.length-1);
  const key=live.map(j=>f[j].toString()).sort().join(",");
  if(!seen.has(key)){out.push(live);seen.add(key)}
 }
 return out;
}
function collision(f,gg){
 const seen=new Map();let special=null;
 for(const g of gg)for(const j of g){
  const line=f[j]&~1n;check(line!==0n);
  const old=seen.get(line);
  if(old){const [h,i]=old;check(h!==g);
   const opposite=Boolean((f[i]^f[j])&1n);
   const u=rank(h.concat(g).map(k=>f[k]));
   if(opposite||u>=3)return {h,i,g,j,opposite,u};
   check(h.length===3&&g.length===3&&u===2);special={h,i,g,j,opposite,u};
  }else seen.set(line,[g,j]);
 }
 return special;
}
function leaf(n,f,gg,want,fixed,groups){
 const all=new Set(f.filter(x=>x>1n).map(x=>x&~1n)),used=new Set();
 for(const g of gg)for(const j of g){const l=f[j]&~1n;check(!used.has(l));used.add(l)}
 const free=[...all].filter(l=>!used.has(l));let count=bit(free.length);
 for(const g of gg)count*=BigInt(g.length);
 const witnesses=[];
 for(let w=0n;w<count&&w<BigInt(want);w++){
  let a=w;const z=new Map();
  for(const g of gg){const t=Number(a%BigInt(g.length));a/=BigInt(g.length);
   for(let j=0;j<g.length;j++){const v=f[g[j]];z.set(v&~1n,BigInt(j===t)^(v&1n))}
  }
  for(const l of free){z.set(l,a&1n);a>>=1n}
  let word=0n;for(let j=0;j<n;j++){const v=f[j],b=(v&1n)^(z.get(v&~1n)||0n);if(b)word|=bit(j)}
  for(const g of groups)check(g.reduce((a,j)=>a+Number(Boolean(word&bit(j))),0)===1,"leaf invalid");
  for(const [j,v] of fixed)check(Number(Boolean(word&bit(j)))===v);
  witnesses.push(word)
 }
 return {count,witnesses};
}
function solve(n,groups,{cap=null,want=2,nodecap=100000,timecap=Infinity,mode="improved",fixed=new Map()}={}){
 check(groups.every(g=>new Set(g).size===g.length&&g.every(j=>Number.isInteger(j)&&j>=0&&j<n)),"invalid exact-one group");
 const info={nodes:0,support:0,unary:0,overlap:0,opposite:0,leaves:0,rootD:null,minDrop:null},start=Date.now();
 const root=affine(n,groups,fixed);if(!root)return {status:"ok",count:0n,witnesses:[],...info};info.rootD=root.d;
 function visit(fixed,cap,want){
  info.nodes++;if(info.nodes>nodecap||Date.now()-start>timecap)throw Error("LIMIT");
  const a=closure(n,groups,fixed,info);if(!a)return {count:0n,witnesses:[]};
  const {f,d}=a,gg=activeGroups(f,groups),col=collision(f,gg);
  if(!col){info.leaves++;const r=leaf(n,f,gg,want,fixed,groups);if(cap!==null&&r.count>cap)r.count=cap;return r}
  const {h,i,g,j,opposite,u}=col;
  let branches,expected;
  if(mode==="baseline"){
   const largest=gg.reduce((a,b)=>a.length>=b.length?a:b);
   if(largest.length>=4){branches=largest.map(k=>unit(largest,k));expected=branches.map(()=>largest.length-1)}
   else {branches=[[[largest[0],0]],unit(largest,largest[0])];expected=[1,2]}
  }else if(!opposite&&u===2){
   const bad=h.find(k=>!g.some(l=>feasible(equations(f,h,k).concat(equations(f,g,l)))));
   check(bad!==undefined,"equal predicates must have equal affine form sets");
   branches=[[[bad,0]]];expected=[1];info.unary++;
  }else if(opposite){
   branches=[unit(g,j).concat([[i,0]]),unit(h,i).concat([[j,0]])];expected=[g.length-1,h.length-1];info.opposite++;
  }else{
   branches=[[[i,0],[j,0]],unit(h,i).concat(unit(g,j))];expected=[1,u];info.overlap++;
  }
  let count=0n,witnesses=[];
  for(let b=0;b<branches.length;b++){
   const next=new Map(fixed);if(!branches[b].every(([j,v])=>force(next,j,v)))continue;
   const q=affine(n,groups,next);if(!q)continue;
   const drop=d-q.d;check(drop>=expected[b],"rank drop below proof bound");
   info.minDrop=info.minDrop===null?drop:Math.min(info.minDrop,drop);
   const z=visit(next,cap===null?null:cap-count,Math.max(0,want-witnesses.length));
   count+=z.count;witnesses.push(...z.witnesses);
   if(cap!==null&&count>=cap)break
  }
  return {count,witnesses};
 }
 try{const r=visit(new Map(fixed),cap,want);check(new Set(r.witnesses).size===r.witnesses.length);return {status:"ok",...r,...info}}
 catch(e){if(e.message==="LIMIT")return {status:"limit",...info};throw e}
}
function sudoku(s){
 const n=Math.sqrt(Math.sqrt(s.length)),w=n*n,grid=[...s].map(x=>x==="."?0:Number(x));
 const box=(r,c)=>Math.floor(r/n)*n+Math.floor(c/n),gs=Array.from({length:4*w*w},()=>[]);
 const clue=new Set();for(let i=0;i<s.length;i++)if(grid[i]){
  const r=Math.floor(i/w),c=i%w,k=grid[i]-1;for(const g of [i,w*w+r*w+k,2*w*w+c*w+k,3*w*w+box(r,c)*w+k]){if(clue.has(g))return null;clue.add(g)}
 }
 const rows=[];for(let i=0;i<s.length;i++)if(!grid[i]){const r=Math.floor(i/w),c=i%w;for(let k=0;k<w;k++){
  const g=[i,w*w+r*w+k,2*w*w+c*w+k,3*w*w+box(r,c)*w+k];if(g.some(j=>clue.has(j)))continue;
  for(const j of g)gs[j].push(rows.length);rows.push([i,k+1])
 }}
 return {n:rows.length,groups:gs.filter((_,i)=>!clue.has(i)),rows};
}
function selftest(){
 let seed=1827456123;function rnd(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n}
 function brute(n,groups,fixed){let count=0n;for(let x=0;x<2**n;x++){
  if([...fixed].some(([j,v])=>((x>>j)&1)!==v))continue;
  if(groups.every(g=>g.reduce((a,j)=>a+((x>>j)&1),0)===1))count++
 }return count}
 const stats={random:0,comparisons:0,improvedNodes:0,baselineNodes:0,unary:0,overlap:0,opposite:0,leaves:0};
 for(let k=0;k<2500;k++){
  const n=1+rnd(11),groups=[],m=1+rnd(12);for(let a=0;a<m;a++){
   const g=[];for(let j=0;j<n;j++)if(rnd(4)===0)g.push(j);if(g.length)groups.push(g)
  }
  if(k%5===0&&groups.length)groups.push(groups[0].slice());
  const fixed=new Map();if(k%3===0)fixed.set(rnd(n),rnd(2));
  const exact=brute(n,groups,fixed);
  for(const mode of ["improved","baseline"]){
   const a=solve(n,groups,{fixed,mode});
   check(a.status==="ok"&&a.count===exact,"brute disagreement "+JSON.stringify({n,groups,k,mode}));
   stats.comparisons++;stats[mode+"Nodes"]+=a.nodes;
   if(mode==="improved"){for(const x of ["unary","overlap","opposite","leaves"])stats[x]+=a[x];
    const b=solve(n,groups,{fixed,cap:2n});check(b.count===(exact>2n?2n:exact));stats.comparisons++}
  }stats.random++;
 }
 const solutions=[];const board=Array(16).fill(0);
 function ref(i){if(i===16){solutions.push(board.join(""));return}
  const r=i>>2,c=i&3;
  for(let v=1;v<=4;v++){let ok=true;for(let j=0;j<i;j++)if(board[j]===v&&((j>>2)===r||(j&3)===c||((j>>3)===(i>>3)&&((j&3)>>1)===(c>>1)))){ok=false;break}
   if(ok){board[i]=v;ref(i+1)}
  }
 }
 ref(0);check(solutions.length===288);
 let sudokuNodes=0;
 for(let k=0;k<200;k++){const s=solutions[rnd(solutions.length)].split("").map(x=>rnd(3)?".":x);if(k%5===0)s[rnd(16)]=String(1+rnd(4));
  const p=s.join(""),expected=BigInt(solutions.filter(x=>s.every((v,i)=>v==="."||v===x[i])).length),q=sudoku(p);
  const a=q?solve(q.n,q.groups):{status:"ok",count:0n,nodes:0};
  check(a.status==="ok"&&a.count===expected,"Sudoku disagreement");sudokuNodes+=a.nodes
 }
 return {...stats,sudoku4:200,sudokuNodes};
}
return {solve,sudoku,selftest,affine};
}
const api=research();
module.exports=api;
if(require.main===module)console.log(JSON.stringify(api.selftest(),null,2));
