// Build static, linkable editions. Browsers need no data fetch or framework.
import {readFileSync,writeFileSync,readdirSync,mkdirSync,existsSync} from 'node:fs';
import {dirname} from 'node:path';
import assert from 'node:assert/strict';
import {atlas,artwork,evidence,esc} from './releases/atlas.mjs';
import {navigation} from './navigation.mjs';
import {hubPage} from './sections.mjs';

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
const origin='https://agentfem.com';
const editions=[];
for(const file of readdirSync(new URL('./releases/',import.meta.url)).filter(f=>/^\d+\.\d+\.\d+\.mjs$/.test(f))){
 const {default:r}=await import('./releases/'+file);
 assert.equal(file,r.version+'.mjs');
 const base='whats-new/'+r.version+'/';
 const projects=r.atlas?evidence(base,r.atlas):[];
 for(const name of [r.share,r.artwork.file,...(r.artwork.sizes||[]).map(([name])=>name),r.video?.file,r.video?.poster].filter(Boolean))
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
 const name=t("What's New",'最新动态');
 const page=(path,r,content)=>{
  const canonical='/'+r.base,url=origin+prefix+canonical,other=(zh?'':'/zh')+path;
  const title='AgentFEM '+r.version+' · '+t(...r.title);
  const description=t(...r.subtitle)+t('. ','。')+t(...r.intro);
  for(const [,asset] of content.matchAll(/(?:href|src|poster)="(\/[^"]*)"/g)){
   const path=asset.split('#')[0];
   if(path.includes('/whats-new/')&&path.endsWith('/'))continue;
   assert(existsSync(new URL(path.slice(1)+(path.endsWith('/')?'index.html':''),root)),asset);
  }
  if(path===canonical)urls.push(url);
  output((prefix+path).slice(1)+'index.html',`<!doctype html>
<html lang="${lang}"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>${esc(title)}</title>
<meta name="description" content="${esc(description)}">
<link rel="canonical" href="${url}">
<link rel="alternate" hreflang="en" href="${origin+canonical}">
<link rel="alternate" hreflang="zh-Hans" href="${origin+'/zh'+canonical}">
<meta property="og:title" content="${esc(title)}">
<meta property="og:description" content="${esc(description)}">
<meta property="og:url" content="${url}">
<meta property="og:image" content="${origin+'/'+r.base+r.share}">
<meta name="twitter:card" content="summary_large_image">
<link rel="stylesheet" href="/site.css?v=nav-7"><link rel="stylesheet" href="/navigation.css?v=2"><link rel="stylesheet" href="/whats-new/release.css?v=5">
<script type="module" src="/navigation.js?v=2"></script><script type="module" src="/whats-new/release.js?v=5"></script>
</head><body>
<a class="skip" href="#content">${t('Skip to content','跳到正文')}</a>
${header(other)}
<main id="content">${content}</main>
${footer}
</body></html>
`);
 };
 const date=r=>new Date(r.date).toLocaleDateString(zh?'zh-CN':'en-US',{month:'long',day:'numeric',year:'numeric',timeZone:'UTC'});
 for(const r of editions){
  const {base,projects,artwork:hero,version,video:v,atlas:cfg}=r;
  const pic=artwork(base,{...hero,alt:r.alt},projects,t);
  let html=`<section class="opening"><div class="wide first">
   <div class="headline">
    <div class="eyebrow"><span>${name}</span><i></i> AgentFEM ${version}</div>
    <h1>${t(...r.title)}</h1><p class="subline">${t(...r.subtitle)}</p>
    <p class="summary">${t(...r.intro)}</p>
   </div>
   <div class="models">${pic}</div>
  </div></section>`;
  if(cfg)html+=atlas({projects,cfg,t});
  if(v)html+=`<section class="wide screening" id="motion">
   <h2>${t(...v.title)}</h2>
   <video controls muted playsinline loop preload="none" poster="/${base}${v.poster}" aria-label="${t(...v.title)}" src="/${base}${v.file}"></video>
   <div class="chapters" hidden>${v.chapters.map(([start,en,cn])=>`<button data-start="${start}">${t(en,cn)}</button>`).join('')}</div>
  </section>`;
  html+=`<div class="wide provenance">${r.credit?'<p>'+t(...r.credit)+'</p>':''}
   <time datetime="${r.date}">AgentFEM ${version} · ${date(r)}</time></div>`;
  assert(!/\.gif\b|<a\b[^>]*href="(?!#)|\sdownload\b/i.test(html),'Keep release stories self-contained');
  page('/'+base,r,html);
 }
 const archive=prefix+'/whats-new/';
 urls.push(origin+archive);
 output(archive.slice(1)+'index.html',hubPage('whats-new',zh,undefined,editions));
}
const map=read('sitemap.xml').replace(/  <url><loc>https:\/\/agentfem.com\/(?:zh\/)?(?:whats-new|benchmarks\/verification)\/.*\n/g,'');
output('sitemap.xml',map.replace('</urlset>',urls.map(url=>'  <url><loc>'+url+'</loc></url>\n').join('')+'</urlset>'));
console.log(urls.length+' pages checked, '+editions.length+' releases.');
