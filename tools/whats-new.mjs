// Build static, linkable editions. Browsers need no data fetch or framework.
import {readFileSync,writeFileSync,readdirSync,mkdirSync,existsSync} from 'node:fs';
import {dirname} from 'node:path';
import assert from 'node:assert/strict';
import {atlas,artwork,evidence,esc} from './releases/atlas.mjs';
import {navigation} from './navigation.mjs';

const root=new URL('../',import.meta.url);
const read=path=>readFileSync(new URL(path,root),'utf8');
const output=(path,html)=>{
 if(process.argv.includes('--check')){
  assert(read(path)===html,'Stale '+path+'; run node tools/whats-new.mjs');
 }else{
  mkdirSync(new URL(dirname(path)+'/',root),{recursive:true});
  writeFileSync(new URL(path,root),html);
 }
};
const repo='https://github.com/haoming-luo/agentfem',origin='https://agentfem.com';
const editions=[];
for(const file of readdirSync(new URL('./releases/',import.meta.url)).filter(f=>/^\d+\.\d+\.\d+\.mjs$/.test(f))){
 const {default:r}=await import('./releases/'+file);
 assert.equal(file,r.version+'.mjs');
 const base='whats-new/'+r.version+'/';
 const projects=r.atlas?evidence(base,r.atlas):[];
 if(r.exercise)assert(projects.some(p=>p.project===r.exercise.project));
 for(const name of [r.share,r.artwork.file,...(r.artwork.sizes||[]).map(([name])=>name),r.video?.file,r.video?.poster,...(r.sources||[]).map(a=>a[2]).filter(s=>s.startsWith('./'))].filter(Boolean))
  assert(existsSync(new URL(base+name,root)),name);
 editions.push({...r,base,projects});
}
editions.sort((a,b)=>b.date.localeCompare(a.date)||b.version.localeCompare(a.version,'en',{numeric:true}));
const releases=editions.map(({version,publishedAt,date})=>{
 assert(publishedAt?.startsWith(date+'T') && publishedAt.endsWith('Z') && Number.isFinite(Date.parse(publishedAt)),version+': set UTC publishedAt');
 return [version,Date.parse(publishedAt)];
}).sort((a,b)=>b[1]-a[1]);
output('whats-new/dates.js','export default '+JSON.stringify(releases)+';\n');
const urls=[];
for(const zh of [false,true]){
 const prefix=zh?'/zh':'',lang=zh?'zh-Hans':'en',t=(en,cn)=>zh?cn:en;
 const {header,footer}=navigation(zh,'whats-new');
 const hub=prefix+'/whats-new/',name=t("What's New",'最新动态');
 const page=(path,r,content)=>{
  const url=origin+prefix+path,other=(zh?'':'/zh')+path;
  const title=path==='/whats-new/'?name+' · AgentFEM':'AgentFEM '+r.version+' · '+t(...r.title);
  const description=t(...r.subtitle)+'. '+t(...r.intro);
  for(const [,asset] of content.matchAll(/(?:href|src|poster)="(\/[^"]*)"/g)){
   const path=asset.split('#')[0];
   if(path.includes('/whats-new/')&&path.endsWith('/'))continue;
   assert(existsSync(new URL(path.slice(1)+(path.endsWith('/')?'index.html':''),root)),asset);
  }
  urls.push(url);
  output((prefix+path).slice(1)+'index.html',`<!doctype html>
<html lang="${lang}"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>${esc(title)}</title>
<meta name="description" content="${esc(description)}">
<link rel="canonical" href="${url}">
<link rel="alternate" hreflang="en" href="${origin+path}">
<link rel="alternate" hreflang="zh-Hans" href="${origin+'/zh'+path}">
<meta property="og:title" content="${esc(title)}">
<meta property="og:description" content="${esc(description)}">
<meta property="og:url" content="${url}">
<meta property="og:image" content="${origin+'/'+r.base+r.share}">
<meta name="twitter:card" content="summary_large_image">
<link rel="stylesheet" href="/site.css?v=nav-7"><link rel="stylesheet" href="/navigation.css"><link rel="stylesheet" href="/whats-new/release.css?v=2">
<script type="module" src="/navigation.js"></script><script type="module" src="/whats-new/release.js"></script>
</head><body>
<a class="skip" href="#content">${t('Skip to content','跳到正文')}</a>
${header(other)}
<main id="content">${content}</main>
${footer}
</body></html>
`);
 };
 const date=r=>new Date(r.date).toLocaleDateString(zh?'zh-CN':'en-US',{month:'long',day:'numeric',year:'numeric',timeZone:'UTC'});
 const lead=r=>{
  const {base,projects,artwork:hero,version}=r;
  const jump=r.atlas?'#checks':r.video?'#motion':'#updates';
  const pic=artwork(base,{...hero,alt:r.alt,positions:hero.positions},projects,t);
  return `<section class="opening"><div class="wide first">
   <div class="headline">
   <div class="eyebrow">${'<a href="'+hub+'">'+name+'</a>'} <i></i> AgentFEM ${version}</div>
   <h1>${t(...r.title)}</h1><p class="subline">${t(...r.subtitle)}</p>
   <p class="summary">${t(...r.intro)}</p>
   <div class="actions"><a class="primary" href="${jump}">${r.atlas?t('Explore checks','浏览验证结果'):t('Explore','了解详情')} ↓</a>
   <a href="${repo}/releases/tag/v${version}">${t('Release notes','版本说明')} ↗</a></div></div>
   ${'<div class="models" data-focus="'+(hero.focus||'')+'">'+pic+'</div>'}
  </div>${r.caption?'<p class="wide caption">'+t(...r.caption)+'</p>':''}</section>`;
 };
 const current=editions[0];
 let archive='',year='';
 for(const r of editions){
  if(year!==r.date.slice(0,4)){
   year=r.date.slice(0,4);
   archive+='<h2>'+year+'</h2>';
  }
  archive+=`<a class="entry" href="${prefix}/${r.base}"><time datetime="${r.date}">${date(r)}</time><strong>AgentFEM ${r.version}</strong><span>${t(...r.title)} →</span></a>`;
 }
 page('/whats-new/',current,`<section class="wide digest"><h1>${name}</h1>
 <a class="feature" href="${prefix}/${current.base}">${artwork(current.base,{...current.artwork,positions:null,alt:current.alt},[],t)}
 <div><small>AgentFEM ${current.version}</small><h2>${t(...current.title)}</h2>
 <p>${t(...current.intro)}</p><span>${t('Explore the release','查看本次更新')} →</span></div></a></section>
 <section class="wide archive">${archive}</section>`);
 for(const r of editions){
  const {video:v,comparison:c,atlas:cfg,exercise:x,base,projects}=r;
  const source=s=>s.startsWith('./')?'/'+base+s.slice(2):repo+'/blob/v'+r.version+'/'+s;
  let html=lead(r);
  if(v)html+=`<section class="wide screening" id="motion">
   <div class="introline"><h2>${t(...v.title)}</h2><p>${t(...v.body)}</p></div>
   <video controls muted playsinline loop preload="none" poster="/${base}${v.poster}" aria-label="${t(...v.title)}" src="/${base}${v.file}"></video>
   <div class="chapters" hidden>${v.chapters.map(([id,start,hz,en,cn])=>`<button data-start="${start}"><small>${id} · ${hz}</small>${t(en,cn)}</button>`).join('')}</div>
   <p class="caption">${t(...v.note)}</p></section>`;
  if(c)html+=`<section class="comparison"><div class="wide split">
   <div><h2>${t(...c.title)}</h2><p>${t(...c.body)}</p><a href="${source(c.link)}">${t(...c.label)} ↗</a></div>
   <div class="dots">${c.rows.map(([en,cn,n])=>`<div><strong>${n}<span> / ${c.total}</span></strong>${t(en,cn)}</div><div aria-hidden="true" style="--n:${c.total}">${'<i></i>'.repeat(n)+'<i class="miss"></i>'.repeat(c.total-n)}</div>`).join('')}</div>
  </div></section>`;
  if(cfg)html+=atlas({projects,cfg,t,prefix,base});
  if(r.changes)html+=`<section class="wide split updates" id="updates">
  <h2>${t('Inside the Solver','求解能力更新')}</h2><div>${r.changes.map(([en,cn,body,zhbody,link])=>`<details><summary>${t(en,cn)}</summary><p>${t(body,zhbody)}</p><a href="${source(link)}">${t('Technical notes','技术说明')} ↗</a></details>`).join('')}</div></section>`;
  if(x)html+=`<section class="exercise"><div class="wide split">
   <figure><img loading="lazy" src="/benchmarks/assets/${x.project}/${x.project}.png" alt="${x.project}"><figcaption class="caption">${t(...x.note)}</figcaption></figure>
   <div><h2>${t(...x.title)}</h2><p>${t(...x.body)}</p>
   <blockquote id="prompt">${esc(t(...x.prompt))}</blockquote>
   <div class="actions"><button hidden id="copyPrompt" class="primary" aria-live="polite">${t('Copy AI prompt','复制 AI 指令')}</button><a href="/benchmarks/downloads/AgentFEM-${x.project}.zip" download>${t('Download','下载')} ${x.project} ↓</a></div></div>
  </div></section>`;
  html+=`<section class="wide provenance"><h2>${t('Explore Further','更多资料')}</h2>
   <div class="datasets"><a href="${prefix}/benchmarks/">${t('All benchmarks','全部验证案例')} →</a>
   ${(r.sources||[]).map(([en,cn,link])=>`<a href="${source(link)}">${t(en,cn)} ↗</a>`).join('')}</div>
   ${r.credit?'<p>'+t(...r.credit)+'</p>':''}
   <time datetime="${r.date}">AgentFEM ${r.version} · ${date(r)}</time></section>`;
  page('/'+base,r,html);
 }
}
const map=read('sitemap.xml').replace(/  <url><loc>https:\/\/agentfem.com\/(?:zh\/)?whats-new\/.*\n/g,'');
output('sitemap.xml',map.replace('</urlset>',urls.map(url=>'  <url><loc>'+url+'</loc></url>\n').join('')+'</urlset>'));
console.log(urls.length+' pages checked, '+editions.length+' releases.');
