import {navigation} from './navigation.mjs';
import {startContent} from './start-content.mjs';
import {researchContent} from './research-content.mjs';
import {beamPaths} from '../beam.mjs';

const origin='https://agentfem.com';
const docs='https://haoming-luo.github.io/agentfem/';
const releases='https://github.com/haoming-luo/agentfem/releases';
const esc=value=>value.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('"','&quot;');
const external='target="_blank" rel="noopener"';
const out=(url,title)=>`<a href="${url}" ${external}>${title}<span aria-hidden="true">↗</span></a>`;
const art=(label,body)=>`<figure>${body}<figcaption>${label}</figcaption></figure>`;

function beam(t){
 const {outline,grid,arrow}=beamPaths(1);
 return `<figure class="beam">
  <svg viewBox="0 0 600 330" role="img" aria-label="${t('Cantilever with the left edge fixed and a downward load on the right.','悬臂梁左端固定，右端受向下载荷。')}">
   <defs>
    <linearGradient id="mesh"><stop stop-color="#5475ff"/><stop offset=".36" stop-color="#27b0ff"/><stop offset=".6" stop-color="#73fffb"/><stop offset=".82" stop-color="#fff1c8"/><stop offset="1" stop-color="#ff9957"/></linearGradient>
    <linearGradient id="shade" x1="0" x2="0" y2="1"><stop stop-color="#e5fdff" stop-opacity=".38"/><stop offset=".44" stop-color="#0d3458" stop-opacity=".14"/><stop offset="1" stop-color="#000" stop-opacity="0"/></linearGradient>
    <pattern id="hatch" width="9" height="9" patternUnits="userSpaceOnUse"><path d="M0 9L9 0" stroke="#829cbd"/></pattern>
   </defs>
   <path d="M51 58H531V126H51" fill="none" stroke="#acc6e6" stroke-opacity=".52" stroke-dasharray="5 6"/>
   <path d="M32 29h19v126H32z" fill="url(#hatch)"/>
   <path id="outline" d="${outline}" fill="url(#mesh)" stroke="url(#mesh)" stroke-width="2"/>
   <path id="surface" d="${outline}" fill="url(#shade)"/>
   <path id="grid" d="${grid}" fill="none" stroke="#071d3c" stroke-opacity=".6" stroke-width="1.1"/>
   <path d="M51 29V155" stroke="#d4edff" stroke-width="3"/>
   <path id="arrow" d="${arrow}" fill="none" stroke="#ffc58e" stroke-width="3" stroke-linecap="round" stroke-linejoin="round"/>
  </svg>
  <div class="gauge">
   <div class="loads" role="group" aria-label="${t('End load','端面载荷')}" hidden>
    <button data-load="1" aria-pressed="true">1 MPa</button>
    <button data-load="0.5" aria-pressed="false">0.5 MPa</button>
   </div>
   <output aria-live="polite" aria-atomic="true"><span>${t('Max. absolute displacement component','位移分量最大绝对值')}</span>≈ <b>0.4274</b> mm</output>
  </div>
  <figcaption>${t('Cantilever · Reference values, deformation exaggerated','悬臂梁 · 算例参考值，变形已放大')}</figcaption>
 </figure>`;
}

function started(t,zh){
 const {prompt,simulation}=startContent(zh);
 return `<section class="feature">
  <div><p class="eyeline">AgentFEM</p>
   <h1>${t('Get Started','快速开始')}</h1>
   <p class="lead">${t('Paste the prompt into an AI agent with terminal access. It will install AgentFEM and check that it’s ready to use.','把提示词发给能操作本机终端的 AI 智能体，它会自动安装 AgentFEM 并检查安装结果。')}</p>
   <div class="actions">
    <button class="solid" data-copy="prompt" hidden><svg width="19" height="19" viewBox="0 0 24 24" stroke="currentColor" fill="none" stroke-width="1.8" aria-hidden="true"><rect x="8" y="8" width="13" height="13" rx="3"/><path d="M15 5a2 2 0 0 0-2-2H5a2 2 0 0 0-2 2v8a2 2 0 0 0 2 2"/></svg>${t('Copy install prompt','复制安装提示词')}</button>

   </div>
   <details class="prompt"><summary>${t('Read the prompt','查看完整提示词')}</summary><pre id="prompt" tabindex="0">${esc(prompt)}</pre></details>
  </div>
  ${beam(t)}
 </section>
 <section class="split" id="first-project">
  <h2>${t('Your First Simulation','第一次仿真')}</h2>
  <div>
   <p>${t('Once installed, ask the same agent to simulate the beam above.','装好后，把这句话发给同一个智能体。')}</p>
   <p id="simulation" tabindex="-1">${esc(simulation)}</p>
   <button class="small-copy" data-copy="simulation" hidden>${t('Copy simulation prompt','复制仿真提示词')}</button>
  </div>
 </section><p class="status" role="status"></p>`;
}

function documentation(t,zh){
 const {topics}=startContent(zh);
 return `<section class="intro">
  <p class="eyeline">AgentFEM</p><h1>${t('Documentation','技术文档')}</h1>
  <div class="actions">${out(docs,t('Full reference','完整英文文档'))}${out(docs+'agentfem.json',t('Installation manifest','智能体安装清单'))}</div>
 </section>
 <section class="split index-list">
  <div><h2>${t('Guides by Task','操作指南')}</h2>
   <label class="find" hidden><svg width="22" height="22" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" aria-hidden="true"><circle cx="10" cy="10" r="7"/><path d="M15 15l6 6"/></svg><input type="search" aria-label="${t('Filter guides','筛选指南')}" placeholder="${t('Filter guides','筛选指南')}"></label>
  </div>
  <div class="topics">${topics.map(({href,title,summary},i)=>`<a href="${href}" ${external} data-search="${['beam 悬臂梁','case.py FEM FEA 建模','heat thermal 温度','compare 校验','MCP Codex Claude AI','dataset 机器学习'][i]}">
    <div><h3>${title}${zh&&i?' <small>英文</small>':''}</h3><p>${summary}</p></div><span aria-hidden="true">↗</span></a>`).join('\n')}
   <p role="status" hidden>${t('No matching guides. Try a shorter term or open the full reference above.','没有匹配的指南。试试更短的关键词，或查看上方的完整文档。')}</p>
  </div>
 </section>`;
}

function research(t,zh){
 const lab='https://lab.haoming-luo.com/';
 return `<section class="feature">
  <div><p class="eyeline">AgentFEM</p><h1>${t('Research','前沿研究')}</h1>
   <p class="lead">${t('Predict how a bracket bends, trace a metal’s loading history, or design a rod from its final shape. Explore the experiments, then work with the datasets and models.','支架的形状怎样影响刚度？金属卸载后，怎样预测它下次受力时的反应？从三个交互实验出发，了解有限元计算和机器学习怎样配合。')}</p>
   <div class="actions"><a href="#gino">${t('Explore experiments','浏览实验')} ↓</a>${out(lab+'open-science/',t('Data and models','数据与模型'))}</div>
  </div>
  ${art(t('GINO · Predicted surface displacement','GINO · 支架表面位移预测'),`<img class="bracket" src="/shape1-field.webp" width="1600" height="1120" alt="${t('Predicted displacement field on a meshed bracket','支架的表面位移预测云图')}">`)}
 </section>
 ${researchContent(zh).map(({id,title,summary,href,links})=>`<section class="split" id="${id}">
  <h2>${title}</h2><div><p>${summary}</p><div class="actions">
   ${out(href,t(id==='gino'?'Open lab (中文)':'Open lab','进入实验室'))}
   ${links.map(link=>out(link.href,link.label)).join('')}
  </div></div></section>`).join('\n')}
 <div class="actions more-lab">${out(lab+t('gallery/en.html','gallery/'),t('Simulation gallery','仿真案例库'))}${out(lab+'ai-finite-element/',t('AI and finite elements','AI 与有限元'))}</div>`;
}

function archive(t,zh,editions,prefix){
 const [r,...rest]=editions;
 const date=iso=>`<time datetime="${iso}">${new Date(iso).toLocaleDateString(zh?'zh-CN':'en-US',{month:'short',day:'numeric',year:'numeric',timeZone:'UTC'})}</time>`;
 const url=prefix+'/'+r.base;
 const rows=[
  ...rest.map(item=>[item.version,item.date,t(...item.title),prefix+'/'+item.base]),
  ['0.6.2','2026-12-28',t('From Material Points to GPU Solvers','从材料积分点到 GPU 求解器')],
  ['0.6.1','2026-12-25',t('Native Acceleration with Conda','通过 Conda 安装原生加速组件')],
  ['0.6.0','2026-12-23',t('Remote Solves, Local Results','远程求解，本地查看结果')]
 ];
 return `<section class="feature">
  <div><h1 class="eyeline">${t("What's New",'最新动态')}</h1>
   <h2 class="big">AgentFEM ${r.version}</h2>
   <p class="deck">${t(...r.title)}</p>
   <p class="lead">${t(...r.intro)}</p>
   <div class="actions"><a class="solid" href="${url}">${t('Explore','查看')} ${r.version}${t('',' 专题')} →</a>${out(releases+'/tag/v'+r.version,t('Release notes','版本说明'))}</div>
  </div>
  <a class="artwork" href="${url}"><img src="/${r.base+ r.artwork.file}" ${r.artwork.sizes?'srcset="'+r.artwork.sizes.map(([n,w])=>'/'+r.base+n+' '+w+'w').join(', ')+'" sizes="(max-width: 800px) 90vw, 45vw"':''} alt="${esc(t(...r.alt))}" width="1344" height="1200"></a>
 </section>
 <section class="split index-list">
  <div><h2>${t('Earlier Releases','往期版本')}</h2><div class="actions">${out(releases,t('All releases on GitHub','GitHub 全部版本'))}</div></div>
  <div class="editions">${rows.map(([v,d,name,link])=>`<a href="${link||releases+'/tag/v'+v}" ${link?'':external}><div>${date(d)}<h3>${v} · ${name}</h3></div><span aria-hidden="true">${link?'→':'↗'}</span></a>`).join('')}</div>
 </section>`;
}

export function hubPage(section,zh,home,editions){
 const t=(a,b)=>zh?b:a,lang=t('en','zh-Hans'),prefix=zh?'/zh':'';
 const {header,footer}=navigation(zh,section,home);
 const path='/'+section+'/',url=origin+prefix+path;
 const pages={
  'get-started': [t('Get Started','快速开始'),t('Use an AI agent to install AgentFEM on Windows x64, macOS or Linux and run your first cantilever simulation.','让 AI 智能体自动安装 AgentFEM，完成第一次悬臂梁仿真。支持 Windows x64、macOS 和 Linux。'),started,['docs','benchmarks']],
  'docs':[t('Documentation','技术文档'),t('AgentFEM guides for finite element modeling, heat transfer, checking simulation results, MCP integration and preparing training data.','AgentFEM 操作指南：有限元建模、瞬态热传导、计算结果对比、智能体 MCP 接口与训练数据准备。'),documentation,['get-started','research']],
  'research':[t('Research','前沿研究'),t('Explore AgentFEM research in physical AI: neural operators, constitutive modeling and inverse design, with open datasets and models.','AgentFEM 的物理 AI 研究：神经算子、神经本构和逆向设计。体验交互实验，查看公开的数据集与模型。'),research,['benchmarks','about']],
  'whats-new':[t("What's New",'最新动态'),t('Explore new AgentFEM features, simulation results and previous releases.','查看 AgentFEM 最新功能、仿真验证结果与历次版本说明。'),archive,['get-started','benchmarks']]
 };
 const [name,description,render,related]=pages[section],title=name+' — AgentFEM';
 const schema={'@context':'https://schema.org','@type':section==='get-started'?'WebPage':'CollectionPage',
  name:title,url,inLanguage:lang,description,isPartOf:{'@id':origin+'/#website','@type':'WebSite',name:'AgentFEM',url:origin+'/'}};

 const names={about:t('About AgentFEM','关于我们'),benchmarks:t('Benchmarks','验证案例')};
 return `<!doctype html>
<html lang="${lang}"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>${title}</title>
<meta name="description" content="${esc(description)}">
<link rel="canonical" href="${url}">
<link rel="alternate" hreflang="en" href="${origin+path}">
<link rel="alternate" hreflang="zh-Hans" href="${origin+'/zh'+path}">
<link rel="alternate" hreflang="x-default" href="${origin+path}">
<meta property="og:type" content="website"><meta property="og:site_name" content="AgentFEM">
<meta property="og:title" content="${title}"><meta property="og:description" content="${esc(description)}">
<meta property="og:url" content="${url}"><meta property="og:image" content="${origin}/share-${t('en','zh')}.jpg">
<script type="application/ld+json">${JSON.stringify(schema)}</script>
${section==='whats-new'?'<script>if(/^#(?:checks|check-[\\w-]+|motion)$/.test(location.hash))location.replace("0.6.3/"+location.search+location.hash)</script>':''}
<link rel="stylesheet" href="/site.css?v=nav-8"><link rel="stylesheet" href="/navigation.css?v=2">
<link rel="stylesheet" href="/sections.css">
<script type="module" src="/navigation.js?v=2"></script>
${['get-started','docs'].includes(section)?'<script type="module" src="/sections.js"></script>':''}
</head><body>
<a class="skip" href="#content">${t('Skip to content','跳到正文')}</a>
${header((zh?'':'/zh')+path)}
<main id="content" class="hub ${section}">
<div class="wide">
 ${render(t,zh,editions,prefix)}
 <div class="next">${related.map(key=>`<a href="${prefix}/${key}/">${names[key]||pages[key][0]} <span aria-hidden="true">→</span></a>`).join('')}</div>
</div></main>
${footer}
</body></html>
`;
}
