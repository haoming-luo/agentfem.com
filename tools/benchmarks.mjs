import {readFileSync, writeFileSync, mkdirSync, lstatSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {execFileSync} from 'node:child_process';
import {fileURLToPath} from 'node:url';
import assert from 'node:assert/strict';
const root=new URL('../', import.meta.url);
import {copy} from './benchmark-copy.mjs';
import {navigation} from './navigation.mjs';
const rows=['benchmarks-external.json','benchmarks.json'].flatMap(file=>JSON.parse(readFileSync(new URL(file,import.meta.url))));
const esc=s=>{assert(typeof s==='string' && s.trim() && !/file:|\/(Users|private|home|tmp)\//i.test(s));return s.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')};
const topics = new Map(readFileSync(new URL('benchmark-topics.txt',import.meta.url),'utf8').trim().split('\n').map(line=>{
 const [id,tags,...words]=line.split('|')
 return [id,{tags:tags.split(' '),words}]
}))
const kinds={'PSCOH reference':'PSCOH 参考值','Cast3M 2026 archive':'Cast3M 2026 计算记录','Deck reference':'Cast3M 题面参考值','Analytical reference':'解析解','Uniform compression':'均匀压缩解','NAFEMS T3':'NAFEMS T3','CEA full-run target':'CEA 完整计算目标值','Acceptance limit':'题设误差上限','Analytical solution':'解析解','Strict upper limit':'误差上限','ONERA reference':'ONERA 存档参考值','Input reference':'题面参考值','Legacy input':'旧版输入参考值','Cell field result':'单元压力计算结果','NAFEMS T4 reference':'NAFEMS T4','NAFEMS T3 reference':'NAFEMS T3','Pass limit for this schedule':'指定步长的误差上限'}
const groups={S:['Solid Mechanics','固体力学'],L:['Fluid Mechanics','流体力学'],H:['Heat Transfer','传热'],X:['Multiphysics','多物理场']}
const hidden={G:['Geometry','几何'],damper:['Contact damping','接触阻尼'],pore:['Poromechanics','多孔介质 孔隙水压力']}
const facets={E:['Elasticity','弹性'],P:['Plasticity','塑性','塑形'],C:['Contact & interfaces','接触与界面'],F:['Fracture & damage','断裂与损伤'],D:['Dynamics','动力学','振动'],v:['Viscous materials','黏性材料','viscosity viscous 粘性 黏性'],p:['Viscoplasticity','黏塑性','粘塑性 viscoplastic'],c:['Creep','蠕变'],u:['Hyperelasticity','超弹性'],t:['Transient','瞬态'],m:['Modal','模态'],b:['Buckling','屈曲'],d2:['2D','二维','2d'],d3:['3D','三维','3d'],a:['Axisymmetric','轴对称'],code:['Downloadable','可下载源码']}
const variants={Contact2D:'Initial Separation',Contact2Djeu:'Prescribed Clearance',Contact2Djeufaible:'Edge-Averaged Gap',Contact3D:'Initial Separation',Contact3Djeu:'Prescribed Clearance',tran10:'Q4',tran12:'T3',tran13:'Q8',tran14:'T6',tran9:'Two-Step Scheme',tran11:'Implicit Scheme',dyna_nl3:'Legacy Load',ther4:'Regular Mesh Only'}
const ids=new Set();
const packages=[];
assert.equal(rows.length,topics.size)
for(const r of rows){
 assert(/^[\w-]+$/.test(r.id)&&!ids.has(r.id));ids.add(r.id);
 assert(Object.hasOwn(kinds,r.comparison.comparison));
 const check=(path,sha)=>{
  assert(path.startsWith('assets/'+r.id+'/')&&!path.includes('..'));
  const url=new URL('benchmarks/'+path,root);
  assert(lstatSync(url).isFile());
  assert.equal(createHash('sha256').update(readFileSync(url)).digest('hex'),sha);
 };
 check(r.poster,r.png_sha256);check(r.animation,r.gif_sha256);
 if(r.code||r.manifest){
  assert(r.code==='assets/'+r.id+'/case.py'&&r.manifest==='assets/'+r.id+'/agentfem.toml')
  check(r.code,r.code_sha256)
  if(r.manifest)check(r.manifest,r.manifest_sha256)
  for(const [name,sha] of Object.entries(r.extra_files||{}))check('assets/'+r.id+'/'+name,sha)
 }
}
for(const zh of [false,true]){
 const tr=(en,cn)=>zh?cn:en;
 const dir=tr('benchmarks/','zh/benchmarks/');
 const other=tr('/zh/benchmarks/','/benchmarks/');
 const {header}=navigation(zh,'benchmarks');
 const homeLink=`<a class="back-home" href="${tr('/','/zh/')}"><span aria-hidden="true">←</span> ${tr('Back to home','返回首页')}</a>`;
 const title=tr('Simulation Benchmarks','仿真验证案例');
 const cards=rows.map(r=>{
 const [,,,,enSize,cnSize]=r.zh||[];
 const {tags:[group,...features],words}=topics.get(r.id)
 const tags=[...group,...features.map(f=>/^[23]$/.test(f)?'d'+f:f)]
 if(r.code)tags.push('code')
 const dict={...hidden,...groups,...facets}
 const aliases=tags.flatMap(t=>{assert(dict[t],t);return dict[t]}).join(' ')
 const c=r.comparison,k=c.comparison;
 const text=copy[r.id]?.[tr('en','zh')]||tr([r.title,r.subtitle,words[5],c.quantity],words.slice(0,4))
 if(!zh&&variants[r.id])text[0]+=' · '+variants[r.id]
 const [name,model,solve,qty]=text.map(esc)
 const note=r.zh?.[3]||words[4]
 const label=esc(tr(k,kinds[k]));
 const unit=esc(tr(c.unit,({'Consistent load units':'力单位','Deck units':'题面单位','Deck length units':'题面长度单位','input length units':'题面长度单位','model length units':'模型长度单位','dimensionless':'无量纲','Ratio to axial peak':'相对轴向峰值','% of peak exact stress':'%（相对理论峰值）','Station mean  /  %':'%（测点平均）','% · short cycle':'%（短周期）','mm · explicit':'mm（显式）','mm · explicit circle':'mm（圆环显式计算）'})[c.unit]||c.unit));
 const num=n=>Number(String(n).replace('−','-').replace('%',''))
 const fmt=n=>String(+num(n).toPrecision(9));
 const entry=(a,b)=>'<dt>'+a+'</dt><dd>'+esc(b)+'</dd>';
 const link=(url,text)=>{assert(/^https:\/\//.test(url));return '<a target="_blank" rel="noopener noreferrer" href="'+esc(url)+'">'+text+' ↗</a>'};
 const archive=r.archive[0]?.source;
 const extra=r.archive.filter(a=>a.observable!==c.key||!c.key).map(a=>entry(esc(a.observable||a.quantity)+' · AgentFEM / Cast3M',fmt(a.AgentFEM)+' / '+fmt(a.Cast3M_2026_archive??a.Cast3M_2026)+' '+a.unit)).join('')
 const archived=k==='Cast3M 2026 archive'||r.id==='dyna_nl3_cea'
 const basis=archived?tr('Cast3M 2026 · Archived run','Cast3M 2026 计算记录'):label
 const x=num(c.measured),y=num(r.id==='dyna_nl3_cea'?r.archive[0].Cast3M_2026:c.reference)
 assert(Number.isFinite(x)&&Number.isFinite(y)&&y!==0,r.id)
 const limit=/limit/.test(k)
 if(limit)assert(x<y,r.id)
 const err=100*Math.abs((x-y)/y)
 const diff=Number(err.toPrecision(9))<0.001?tr('less than 0.001%','小于 0.001%'):tr('about ','约为 ')+Number(err.toPrecision(2))+'%'
 const badge='<span aria-hidden="true">✅</span> '+tr('Checked against ','已核对 · ')+basis
 const result=limit?tr(qty+' is below the specified limit.',qty+'低于规定上限。'):
  err===0?tr(qty+' matches the reference.',qty+'与参考值一致。'):
  unit==='°C'||unit==='K'?tr(qty+' is '+Number(Math.abs(x-y).toPrecision(2))+' '+unit+(x>y?' above':' below')+' the reference.',qty+'比参考值'+(x>y?'高':'低')+' '+Number(Math.abs(x-y).toPrecision(2))+' '+unit+'。'):
  /error|discrepancy/i.test(c.quantity)?tr(qty+': '+fmt(x)+' vs '+fmt(y)+' '+unit+'.',qty+'：本次计算 '+fmt(x)+'，参考值 '+fmt(y)+'（'+unit+'）。'):
  r.id==='dyna7'?tr('Both frequencies differ by less than 0.001%.','两种振型的频率相对偏差均小于 0.001%。'):
  tr(qty+' differs by '+diff+'.',qty+'与基准值的相对偏差'+diff+'。');
 const keywords=esc([r.id,r.deck,r.category,r.title,r.subtitle,name,aliases,...words.slice(0,3),...(copy[r.id]?.zh||[]),model,solve].join(' '))
 const source=r.source_label||'Cast3M / '+r.deck
 const build=r.requires_source_build?tr('Requires development build ','需使用开发版 ')+link(r.deck_url,r.source_verified_commit.slice(0,8))+tr(' · Serial only',' · 仅串行'):''
 const command=r.requires_source_build?'agentfem run --local-runtime --run-id baseline --require-verified':'agentfem run --name baseline --require-verified'
 const zip='AgentFEM-'+r.id+'.zip'
 if(zh&&r.code){
  const readme=[
   '# '+name+' / '+r.title,'',model,solve,'',r.subtitle,'',
   '## 运行 / Run','',
   '本包包含案例脚本与项目配置，不含求解器。请使用已配置 FEniCSx 的 AgentFEM 环境。',
   'This project includes the script and configuration, not the solver. Use an AgentFEM environment with FEniCSx.',
   '验证版本 / Tested build: AgentFEM '+r.version+' ('+(r.source_verified_commit||r.commit)+').',
   ...(r.source_verified_commit?['图示结果版本 / Original results: '+r.commit+'.']:[]),
   ...(r.id.startsWith('Contact')?['接触案例的场输出需要 XDMF/HDF5 支持。 / Contact field output requires XDMF/HDF5 support.']:[]),
   '开发版接口可能与正式版不同。 / Development APIs may differ from stable releases.',
   ...(r.requires_source_build?['需使用上方开发提交及原生算子，仅限串行计算。正式版 0.6.3 不含这些接口。',
    'Use this exact development build with native operators on one rank. Stable 0.6.3 lacks these APIs.',r.deck_url,
    '只用于数值对照，未附带原程序。 / Numerical reference only. Original solver not included.']:[]),
   'https://github.com/haoming-luo/agentfem','',
   '解压后，在包含 agentfem.toml 的目录中运行以下命令，结果保存在 outputs/。',
   'Extract the ZIP and run these commands beside agentfem.toml. Results are saved in outputs/.','',
   '    agentfem --version','    '+command,'',
   '## 对照 / Comparison','',
   qty+' / '+c.quantity,'',
   '- AgentFEM: '+c.measured+' '+c.unit,
   '- '+label+' / '+k+': '+c.reference+' '+c.unit,'',
   result,'',note,'',[r.scope,r.note].filter(Boolean).join(' '),'',
   '## 来源 / Sources','', 'https://agentfem.com/zh/benchmarks/#'+r.id,
   'https://agentfem.com/benchmarks/#'+r.id,r.deck_url,...(archive?[archive]:[]),''
  ].join('\n')
  packages.push({id:r.id,readme,files:{'case.py':r.code_sha256,'agentfem.toml':r.manifest_sha256,...r.extra_files}})
 }
 return `<details id="${r.id}" data-tags="${tags.join(" ")}" data-terms="${keywords}"><summary><img loading="lazy" src="/benchmarks/${r.poster}" alt="">
 <div class="caption"><h2>${name}</h2><small>${badge}</small></div></summary>
 <div class="spread"><div>
 <button type="button" data-gif="/benchmarks/${r.animation}"><img src="/benchmarks/${r.poster}" loading="lazy" alt="${name}"><span>${tr('Play animation','播放动图')}</span></button></div>
 <div class="story"><h3>${tr('Problem','题目')}</h3><p>${model}</p><h3>${tr('Simulation','仿真流程')}</h3><p>${solve}</p>
 <div class="proof"><h3>${badge}</h3><p>${result}</p></div>
 <div class="credit">${tr('Source','来源')} · ${r.source_label?esc(source):link(r.deck_url,source)}${archive?link(archive,tr('Pyrucast archive','Pyrucast 存档')):''}</div>
 <details class="evidence"><summary>${tr('Values and assumptions','详细数据与适用范围')}</summary>
 <dl>${entry(tr('Quantity','对照量'),qty)}
 ${entry('AgentFEM',fmt(c.measured)+' '+unit)}${entry(label,fmt(c.reference)+' '+unit)}${extra}
${enSize?entry(tr('Model size','计算规模'),tr(enSize,cnSize)):''}
 ${entry(tr('Build','计算版本'),r.version+' · '+tr('development','开发版')+' · '+r.commit.slice(0,8))}
${r.source_verified_commit?entry(tr('Download tested on','下载包复算版本'),r.source_verified_commit.slice(0,8))+'\n':''} ${entry(tr('Scope and display','适用范围与显示方式'),tr([r.scope,r.note].filter(Boolean).join(' '),note))}</dl></details>
 ${build?'<p>'+build+'</p>\n ':''}${r.code?'<a class="project-zip" download="'+zip+'" href="/benchmarks/downloads/'+zip+'"><svg aria-hidden="true" width="18" height="18" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-linecap="round" stroke-linejoin="round" stroke-width="1.8"><path d="M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4"/></svg>'+tr('Download Example','下载完整案例')+' <small>ZIP</small></a>':''}</div></div></details>`
 }).join('\n');
 const html=`<!doctype html>
<html lang="${tr('en','zh-Hans')}"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="canonical" href="https://agentfem.com/${dir}">
<link rel="alternate" hreflang="en" href="https://agentfem.com/benchmarks/">
<link rel="alternate" hreflang="zh-Hans" href="https://agentfem.com/zh/benchmarks/">
<link rel="alternate" hreflang="x-default" href="https://agentfem.com/benchmarks/">
<title>${title} — AgentFEM</title>
<meta name="description" content="${tr('Compare AgentFEM simulations with reference results from Cast3M, PSCOH and analytical solutions. Download selected projects.','将 AgentFEM 计算结果与 Cast3M、PSCOH 计算记录和解析解对照。查看验证方法，下载可复算的工程文件。')}">
<link rel="stylesheet" href="/benchmarks/library.css?v=7">
<link rel="stylesheet" href="/navigation.css?v=2">
<script type="module" src="/navigation.js?v=2"></script></head>
<body>${header(other)}
<main><section><div>${homeLink}<h1>${title}</h1>

<p>${tr('Explore finite element models and compare results with archived runs, analytical solutions and published benchmarks.','从建模到求解，对照 Cast3M、PSCOH 计算记录、解析解与题面基准。')}</p></div>
<img src="/benchmarks/mesh.svg" alt=""></section>
<div id="filters" hidden>
<div class="topics">${Object.entries({all:['All','全部'],...groups}).map(([id,t])=>'<button data-group="'+id+'">'+tr(t[0],t[1])+'</button>').join('')}</div>
<div class="tools"><input type="search" autocomplete="off" aria-label="${tr('Search cases','搜索案例')}" placeholder="${tr('Search by topic or case ID','搜索问题、材料或题号')}"><button id="more" aria-expanded="false" aria-controls="tags">${tr('Filters','筛选')} <span>＋</span></button><output aria-live="polite"></output></div>
<div id="tags" hidden>${Object.entries(facets).map(([id,t])=>'<button data-tag="'+id+'">'+tr(t[0],t[1])+'</button>').join('')}</div>
<button id="clear" hidden>${tr('Clear filters','清空筛选')} ×</button><div id="empty" hidden>${tr('No matching cases.','没有符合条件的案例。')}</div></div>
<div class="gallery">${cards||'<p class="pending">'+tr('The first cases are under review.','首批案例正在审核中。')+'</p>'}</div>
<aside>${tr('How to read a comparison','如何读懂对照结果')}</aside>
<div class="guide">${[
 [tr('Archived runs','计算记录'),tr('Compare against the specified Cast3M or PSCOH run. Check loads, constraints and units before comparing values.','参考值取自注明的 Cast3M 或 PSCOH 计算记录。先核对载荷、约束和单位，再比较数值。')],
 [tr('Analytical solutions','解析参考'),tr('The reference comes from the equations in the problem statement, not a second solver run.','参考值由题目给出的方程或公式算出，不代表另一款软件的计算结果。')],
 [tr('Scope','适用范围'),tr('Equivalent models and development builds are marked. Agreement on one quantity is not industrial certification.','等效建模和开发版本会单独标明。某个物理量吻合，不等于整个模型通过工业认证。')]
 ].map(([h,p])=>'<article><h2>'+h+'</h2><p>'+p+'</p></article>').join('')}</div></main>
<dialog aria-labelledby="case-title"><div class="panel">
<div class="top">${homeLink}<a class="case-language" href="${other}">${tr('中文','EN')}</a><button type="button" aria-label="${tr('Close','关闭')}" autofocus>×</button></div>
<h2 id="case-title"></h2><div class="content"></div></div></dialog>
<script type="module" src="/benchmarks/library.js?v=6"></script></body></html>\n`;
 const file=new URL(dir+'index.html',root);
 if(process.argv.includes('--check'))assert.equal(readFileSync(file,'utf8'),html);
 else{mkdirSync(new URL(dir,root),{recursive:true});writeFileSync(file,html)}
}
execFileSync('python3',[fileURLToPath(new URL('benchmark-zips.py',import.meta.url)),...(process.argv.includes('--check')?['--check']:[])],{input:JSON.stringify(packages),stdio:['pipe','inherit','inherit']})
