// Run after generating both languages and all release and benchmark pages.
import assert from 'node:assert/strict';
import {readFileSync, statSync} from 'node:fs';

const root=new URL('../',import.meta.url), origin='https://agentfem.com';
const read=file=>readFileSync(new URL(file,root),'utf8');
const sitemap=new Set([...read('sitemap.xml').matchAll(/<loc>([^<]+)<\/loc>/g)].map(m=>m[1]));
const sections=['get-started/','benchmarks/','whats-new/','docs/','research/','about/'];
const anchors=html=>[...html.matchAll(/<a\s[^>]*?>/g)].map(m=>m[0]);
const href=tag=>tag?.match(/\shref="([^"]*)"/)?.[1];
const pages=new Map();
for(const prefix of ['/','/zh/']){
 for(const section of ['',...sections,'whats-new/0.6.3/']){
  const path=prefix+section, url=origin+path, html=read(path.slice(1)+'index.html');
  pages.set(path,html);
  assert(sitemap.has(url),path+' missing from sitemap');
  const meta=[...html.matchAll(/<link\s[^>]*?>/g)].map(m=>m[0]);
  const canonical=meta.filter(tag=>tag.includes('rel="canonical"'));
  assert.deepEqual(canonical.map(href),[url],path+' canonical');
  for(const [lang,base] of [['en','/'],['zh-Hans','/zh/']]){
   const alternates=meta.filter(tag=>tag.includes('rel="alternate"')&&tag.includes('hreflang="'+lang+'"'));
   assert.deepEqual(alternates.map(href),[origin+base+section],path+' alternate '+lang);
  }
  const toggle=anchors(html).find(tag=>tag.includes('id="lang"'));
  assert.equal(href(toggle),(prefix==='/'?'/zh/':'/')+section,path+' language switch');
  const nav=html.match(/<nav\b[^>]*\sid="links"[^>]*>[\s\S]*?<\/nav>/)?.[0]||'';
  const links=anchors(nav).map(href);
  for(const item of sections)assert(links.includes(prefix+item),path+' missing nav link '+prefix+item);
 }
}
for(const [path,html] of pages){
 for(const tag of anchors(html)){
  const target=href(tag);
  if(target===undefined)continue;
  const url=new URL(target,origin+path);
  if(url.origin!==origin)continue;
  const file=url.pathname.slice(1).replace(/(^|\/)$/,'$1index.html');
  const context=path+' → '+target;
  assert(statSync(new URL(file,root),{throwIfNoEntry:false})?.isFile(),context);
  if(!url.hash||!pages.has(url.pathname))continue;
  const id=decodeURIComponent(url.hash.slice(1));
  assert(pages.get(url.pathname).includes(' id="'+id+'"'),context+' missing anchor');
 }
}
console.log(pages.size+' pages: sitemap, canonical, translations, navigation and local links verified.');
