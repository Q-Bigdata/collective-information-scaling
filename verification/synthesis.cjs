"use strict";
// Two successive intercept-only random-effects fits. Input is an array of curve records.
const sum = xs => xs.reduce((a,b)=>a+b,0);
const finite = x => x!=="" && x!=null && Number.isFinite(+x);
function groups(x, key) {
  const m=new Map();
  for(const v of x){const k=key(v);if(!m.has(k)) m.set(k,[]);m.get(k).push(v);}
  return [...m];
}
function minimize(f,a=0,b=4) {
  const l=a,u=b;
  for(let i=0;i<78;i++){
    const x=a+(b-a)*0.38196601125,y=a+(b-a)*0.61803398875;
    if(f(x)<f(y)) b=y; else a=x;
  }
  return [l,(a+b)/2,u].sort((x,y)=>f(x)-f(y))[0];
}
function combine(rows,t) {
  const w=rows.map(r=>1/(r.v+t)), sw=sum(w);
  const y=sum(rows.map((r,i)=>w[i]*r.y))/sw;
  const q=sum(rows.map((r,i)=>w[i]*(r.y-y)**2));
  return {y,v:1/sw,q,nll2:Math.log(sw)-sum(w.map(Math.log))+q};
}
function fit(x) {
  if(x.length===1) return {...x[0],tau2:0};
  const max=Math.max(4,...x.map(r=>r.y*r.y*4));
  const t=minimize(t=>combine(x,t).nll2,0,max);
  return {...combine(x,t),tau2:t};
}
// Quantiles for 95% two-sided intervals with 1-12 degrees of freedom.
const qt=[NaN,12.70620474,4.30265273,3.18244631,2.77644511,2.57058184,2.44691185,2.36462425,2.30600414,2.26215716,2.22813885,2.20098516,2.17881283];
function summarize(rows,label){
  const m=groups(rows,r=>r.study).map(([study,x])=>({study,...fit(x)}));
  const n=m.length, f=fit(m),se=Math.sqrt(f.v*f.q/(n-1)),k=qt[n-1];
  if(!k) throw Error("Expected between 2 and 13 sources");
  const p=k*Math.sqrt(se*se+f.tau2);
  return {label,curves:rows.length,sources:n,est:f.y,se,lo:f.y-k*se,hi:f.y+k*se,piLo:f.y-p,piHi:f.y+p,
    negative:m.filter(x=>x.y<0).length,equal:sum(m.map(r=>r.y))/n,tau2:f.tau2};
}
// Restricted likelihood for a nested random intercept model using block reduction.
// CR2 uses the fitted marginal covariance as its working target (intercept only).
function nested(rows){
  const blocks=groups(rows,r=>r.study);
  function profile(c){
    const b=blocks.map(([,g])=>combine(g,c)),s=fit(b);
    return {obj:sum(b.map(t=>t.nll2))+s.nll2,b,s};
  }
  const c=minimize(c=>profile(c).obj);
  const {b,s}=profile(c);
  const h=b.map(z=>s.v/(z.v+s.tau2)), a=h.map(x=>x*x/(1-x));
  const se=Math.sqrt(sum(h.map((x,i)=>(x*(b[i].y-s.y))**2/(1-x))));
  const df=1/(sum(h.map(x=>x*x))+sum(a)**2-sum(a.map(x=>x*x)));
  return {estimate:s.y,cr2:se,df,source:s.tau2,curve:c};
}
function analyze(curves) {
  const primary=curves.filter(x=>x.primary_eligible==="TRUE");
  function select(d,y="delta_best",v="v_best"){
    return d.filter(x=>finite(x[y])&&finite(x[v])&&+x[v]>0)
      .map(x=>({study:x.study_id,y:+x[y],v:+x[v],id:x.curve_id}));
  }
  const base=select(primary);
  if(base.length!==primary.length) throw Error("Incomplete eligible effects");
  const all=[],add=(label,rows)=>all.push(summarize(rows,label));
  add("primary",base);
  add("fitted",select(primary.filter(x=>x.anchor_above_chance==="TRUE"),"delta_fit","v_fit"));
  add("rho_no_boundary",select(primary.filter(x=>+x.rho_best<.999),"rho_best","v_rho_best"));
  add("rho_include_boundary",select(primary,"rho_best","v_rho_best"));
  add("up_to_three_times",select(primary,"delta_w3","v_w3"));
  add("without_preprints",base.filter(x=>!["atasoy2025","siemensma2024","navajas2018"].includes(x.study)));
  add("crowds_one_source",base.map(x=>x.study.startsWith("crowd_")?{...x,study:"crowds"}:x));
  for(const [s] of groups(base,x=>x.study))add("omit_"+s,base.filter(x=>x.study!==s));
  return {all,nested:nested(base)};
}

function readTable(file){
  const s=require("node:fs").readFileSync(file,"utf8").replace(/^\uFEFF/,"").replace(/\r\n/g,"\n");
  const rows=[];let q=false,token="",row=[];
  for(let i=0;i<s.length;i++){
    const c=s[i];
    if(c==='"'){
      if(q&&s[i+1]==='"'){token+='"';i++;}
      else q=!q;
    }else if(!q&&(c===","||c==="\n")){
      row.push(token);token="";
      if(c==="\n"){rows.push(row);row=[];}
    }else token+=c;
  }
  if(q) throw Error("Unclosed quote");
  if(row.length||token.length)rows.push([...row,token]);
  const headers=rows.shift();
  return rows.map(a=>{
    if(a.length!==headers.length)throw Error("Unexpected record length");
    return Object.fromEntries(headers.map((k,i)=>[k,a[i]]));
  });
}
if(require.main===module) {
  const rows=readTable(process.argv[2]);
  if(rows.length!==56||new Set(rows.map(x=>x.curve_id)).size!==56)throw Error("Expected 56 distinct curve records");
  const results=analyze(rows);
  if(results.all[0].curves!==55||results.all[0].sources!==10)throw Error("Unexpected primary set");
  console.log(JSON.stringify(results,null,2));
}
module.exports={analyze,readTable,summarize,groups};
