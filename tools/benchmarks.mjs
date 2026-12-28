import {readFileSync, writeFileSync, mkdirSync, lstatSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
const root=new URL('../', import.meta.url);
import {copy} from './benchmark-copy.mjs';
const rows=JSON.parse(readFileSync(new URL('benchmarks.json',import.meta.url)));
const esc=s=>{assert(typeof s==='string' && s.trim() && !/file:|\/(Users|private|home|tmp)\//i.test(s));return s.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')};
const kinds={'Cast3M 2026 archive':'Cast3M 2026 计算记录','Deck reference':'题面参考值','Analytical reference':'解析参考','Uniform compression':'均匀压缩参考','NAFEMS T3':'NAFEMS T3','CEA full-run target':'CEA 完整计算目标值'};
const ids=new Set();
for(const r of rows){
 assert(/^[\w]+$/.test(r.id)&&!ids.has(r.id));ids.add(r.id);
 assert(Object.hasOwn(kinds,r.comparison.comparison));
 const check=(path,sha)=>{
  assert(path.startsWith('assets/'+r.id+'/')&&!path.includes('..'));
  const url=new URL('benchmarks/'+path,root);
  assert(lstatSync(url).isFile());
  assert.equal(createHash('sha256').update(readFileSync(url)).digest('hex'),sha);
 };
 check(r.poster,r.png_sha256);check(r.animation,r.gif_sha256);
 if(r.code||r.manifest){
  assert.equal(r.id,'plas8');
  check(r.code,'5280b46e39f19c9088f13d9eaf534a916f6b13050034660451ae3c2e8c1bd247');
  check(r.manifest,'e7b9b13cd352052d1bdbb428472b16544aeba15929be631f89e2438f02a0009f');
 }
}
for(const zh of [false,true]){
 const tr=(en,cn)=>zh?cn:en;
 const dir=tr('benchmarks/','zh/benchmarks/');
 const other=tr('/zh/benchmarks/','/benchmarks/');
 const title=tr('Simulation Benchmarks','仿真验证案例');
 const cards=rows.map(r=>{
 const [,,,note,enSize,cnSize]=r.zh;
 const c=r.comparison,k=c.comparison;
 const [name,model,solve,qty]=copy[r.id][tr('en','zh')].map(esc);
 const label=esc(tr(k,kinds[k]));
 const unit=esc(tr(c.unit,({'Consistent load units':'一致单位制力单位','Deck units':'题面单位','Deck length units':'题面长度单位','input length units':'输入长度单位'})[c.unit]||c.unit));
 const fmt=n=>String(+Number(n).toPrecision(9));
 const entry=(a,b)=>'<dt>'+a+'</dt><dd>'+esc(b)+'</dd>';
 const link=(url,text)=>{assert(/^https:\/\//.test(url));return '<a target="_blank" rel="noopener noreferrer" href="'+esc(url)+'">'+text+' ↗</a>'};
 const extra=r.archive.filter(a=>a.observable==='G1'||a.Cast3M_2026).map(a=>entry(a.observable==='G1'?tr('G1 · AgentFEM / archive','G1 · AgentFEM / 存档'):'Cast3M 2026 '+tr('archive','计算记录'),(a.observable==='G1'?fmt(a.AgentFEM)+' / ':'')+fmt(a.Cast3M_2026_archive??a.Cast3M_2026)+' '+unit)).join('');
 const archive=r.archive[0]?.source;
 const basis=archive?tr('Cast3M 2026 · Archived run','Cast3M 2026 计算记录'):
  k==='Deck reference'?tr('Cast3M · Problem reference','Cast3M 题面参考值'):
  k==='Uniform compression'?tr('Uniform compression solution','均匀压缩解'):label;
 const checks=archive?r.archive.map(a=>{
  assert.equal(a.case,r.id);
  return [Number(a.AgentFEM),Number(a.Cast3M_2026_archive??a.Cast3M_2026)];
 }):[[Number(c.measured),Number(c.reference)]];
 assert(checks.every(([x,y])=>Number.isFinite(x)&&Number.isFinite(y)&&y!==0));
 const err=Math.max(...checks.map(([x,y])=>100*Math.abs((x-y)/y)));
 const diff=Number(err.toPrecision(9))<0.001?tr('less than 0.001%','小于 0.001%'):tr('about ','约为 ')+Number(err.toPrecision(2))+'%';
 const badge='<span aria-hidden="true">✅</span> '+tr('Checked against ','已核对 · ')+basis;
 const result=err===0?tr(qty+' matches the reported value.',qty+'与参考值一致。'):
  r.id==='tran8'?tr('The temperature at C is 0.29 °C above the reference.','C 点温度比参考值高 0.29 °C。'):
  r.id==='dyna7'?tr('Both frequencies differ by less than 0.001%.','两种振型的频率相对差均小于 0.001%。'):
  tr(qty+' differs by '+diff+'.',qty+'与基准值的相对偏差'+diff+'。');
 return `<details id="${r.id}"><summary><img loading="lazy" src="/benchmarks/${r.poster}" alt="">
 <div class="caption"><h2>${name}</h2><small>${badge}</small></div></summary>
 <div class="spread"><div>
 <button type="button" data-gif="/benchmarks/${r.animation}"><img src="/benchmarks/${r.poster}" loading="lazy" alt="${name}"><span>${tr('Play animation','播放动图')}</span></button></div>
 <div class="story"><h3>${tr('Problem','题目')}</h3><p>${model}</p><h3>${tr('Simulation','仿真流程')}</h3><p>${solve}</p>
 <div class="proof"><h3>${badge}</h3><p>${result}</p></div>
 <div class="credit">${tr('Source','来源')} · ${link(r.deck_url,'Cast3M / '+r.deck)}${archive?link(archive,tr('Pyrucast archive','Pyrucast 存档')):''}</div>
 <details class="evidence"><summary>${tr('Values and assumptions','详细数据与适用范围')}</summary>
 <dl>${entry(tr('Quantity','对照量'),qty)}
 ${entry('AgentFEM',fmt(c.measured)+' '+unit)}${entry(label,fmt(c.reference)+' '+unit)}${extra}
${enSize?entry(tr('Model size','计算规模'),tr(enSize,cnSize)):''}
 ${entry(tr('Build','计算版本'),r.version+' · '+tr('development','开发版')+' · '+r.commit.slice(0,8))}
 ${entry(tr('Scope and display','适用范围与显示方式'),tr([r.scope,r.note].filter(Boolean).join(' '),note))}</dl></details>
 ${r.code?'<a download href="/benchmarks/'+r.code+'">case.py ↓</a><a download href="/benchmarks/'+r.manifest+'">agentfem.toml ↓</a>':''}</div></div></details>`
 }).join('\n');
 const html=`<!doctype html>
<html lang="${tr('en','zh-Hans')}"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="canonical" href="https://agentfem.com/${dir}">
<link rel="alternate" hreflang="en" href="https://agentfem.com/benchmarks/">
<link rel="alternate" hreflang="zh-Hans" href="https://agentfem.com/zh/benchmarks/">
<link rel="alternate" hreflang="x-default" href="https://agentfem.com/benchmarks/">
<title>${title} — AgentFEM</title><link rel="stylesheet" href="/benchmarks/library.css?v=2"></head>
<body><header><a class="brand" href="${tr('/','/zh/')}">AgentFEM</a><a id="swap" href="${other}">${tr('中文','EN')}</a></header>
<main><section><div><h1>${title}</h1>
<p>${tr('See how each model is built and which results are checked against Cast3M runs, published targets or analytical solutions.','看每个模型如何求解，再用 Cast3M 实算记录、题面参考值或解析解核对关键结果。')}</p></div>
<img src="/benchmarks/mesh.svg" alt=""></section>
<div class="gallery">${cards||'<p class="pending">'+tr('The first cases are under review.','首批案例正在审核中。')+'</p>'}</div>
<aside>${tr('How to read a comparison','如何读懂对照结果')}</aside>
<div class="guide">${[
 [tr('Archived runs','计算记录'),tr('The reference is a recorded Cast3M 2026 result. Check the loads, constraints and units before comparing values.','参考值来自 Cast3M 2026 的实际计算结果。先核对载荷、约束和单位，再比较数值。')],
 [tr('Analytical solutions','解析参考'),tr('The reference comes from the equations in the problem statement, not a second solver run.','参考值由题目给出的方程或公式算出，不代表另一款软件的计算结果。')],
 [tr('Scope','适用范围'),tr('Equivalent models and development builds are marked. Agreement on one quantity is not industrial certification.','等效建模和开发版本会单独标明。某个物理量吻合，不等于整个模型通过工业认证。')]
 ].map(([h,p])=>'<article><h2>'+h+'</h2><p>'+p+'</p></article>').join('')}</div></main>
<dialog aria-labelledby="case-title"><div class="panel">
<div class="top"><a href="${other}">${tr('中文','EN')}</a><button type="button" aria-label="${tr('Close','关闭')}" autofocus>×</button></div>
<h2 id="case-title"></h2><div class="content"></div></div></dialog>
<script type="module" src="/benchmarks/library.js?v=2"></script></body></html>\n`;
 const file=new URL(dir+'index.html',root);
 if(process.argv.includes('--check'))assert.equal(readFileSync(file,'utf8'),html);
 else{mkdirSync(new URL(dir,root),{recursive:true});writeFileSync(file,html)}
}
