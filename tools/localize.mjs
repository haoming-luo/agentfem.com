// Edit index.html (including its data-* translations), then run
// node tools/localize.mjs. Commit both homepages and all generated sections.
import {hubPage} from './sections.mjs';
import {readFileSync, mkdirSync, writeFileSync, statSync} from 'node:fs';
import assert from 'node:assert/strict';
import {aboutPage} from './about.mjs';
const root=new URL('../',import.meta.url);
const read=path=>readFileSync(new URL(path,root),'utf8');
const en=read('index.html');
const attrs=[['href','zhref','enhref'],['content','content','encontent'],
 ['aria-label','label','enlabel'],['alt','alt','enalt']];
// Only localize marked leaf elements; preserve embedded simulation data verbatim.
let zh=en.replace('<html lang="en">','<html lang="zh-Hans">')
 .replace('hreflang="zh-Hans" lang="zh-Hans"','hreflang="en" lang="en"')
 .replace(/<([a-z0-9]+)([^<>]*? data-cn="([^"]*)"[^<>]*)>([^<>]*)<\/\1>/gi,
  (_,tag,attributes,cn,text)=>{
   assert(text && cn,'Expected non-empty translation: '+tag);
   return '<'+tag+attributes+' data-en="'+text.replaceAll('"','&quot;')+'">'+cn+'</'+tag+'>';
  });
assert.equal(zh.match(/ data-en="/g).length,en.match(/ data-cn="/g).length,'data-cn requires plain text');
for(const [attr,key,backup] of attrs){
 const matcher=new RegExp('<[a-z0-9]+[^<>]*? data-'+key+'="([^"]*)"[^<>]*>','gi');
 zh=zh.replace(matcher,(tag,cn)=>{
  const original=new RegExp(' '+attr+'="([^"]*)"');
  assert(original.test(tag),'Missing '+attr+' for '+key);
  return tag.replace(original,(_,text)=>' '+attr+'="'+cn+'" data-'+backup+'="'+text+'"');
 });
}
const sitemap=read('sitemap.xml');
const jsonld=html=>JSON.parse(html.match(/<script type="application\/ld\+json">(.+?)<\/script>/)[1]);
for(const file of ['about/about.js','about/about.css','about/knot.webp','about/knot-1008.webp']){
 assert(statSync(new URL(file,root)).size>0,file);
}
const player=read('main.js');
assert(!/min[_-]resolution/.test(player+en),'Allow adaptive film playback');
assert(player.includes("addEventListener('playing'")&&player.includes('filmNative.play()'));
assert(statSync(new URL(player.match(/import\('(\.\/vendor\/hls-[^']+)'\)/)[1],root)).size>0);
for(const [html,path,other,locale] of [[en,'/','/zh/','en'],[zh,'/zh/','/','zh-Hans']]){
 const url='https://agentfem.com'+path;
 for(const section of ['get-started','docs','research']){
  const name=path.slice(1)+section+'/',page=hubPage(section,locale!=='en',html);
  assert(sitemap.includes('<loc>'+url+section+'/</loc>'));
  if(process.argv.includes('--check'))assert(read(name+'index.html')===page,'Regenerate '+name);
  else{
   mkdirSync(new URL(name,root),{recursive:true});
   writeFileSync(new URL(name+'index.html',root),page);
  }
 }
 const dir=path.slice(1)+'about/',about=aboutPage(locale!=='en',html);
 assert(sitemap.includes('<loc>'+url+'about/</loc>'));
 assert(about.includes('rel="canonical" href="'+url+'about/"'));
 assert(about.includes('id="lang" href="'+other+'about/"'));
 const graph=jsonld(about)['@graph'],person=graph.find(e=>e['@type']==='Person');
 assert.equal(person.name,'Haoming Luo');
 assert.equal(person.alternateName,'罗昊鸣');
 assert(person.sameAs.includes('https://github.com/haoming-luo'));
 assert.equal(jsonld(html).creator['@id'],person['@id']);
 assert.equal(person['@id'],'https://agentfem.com/about/#haoming-luo');
 const copy=about.match(/<p id="summary">(.+?)<\/p>/)[1].replace(/<[^>]+>/g,'');
 assert.equal(copy,graph.find(e=>e['@type']==='AboutPage').description);
 assert(copy.includes(locale==='en'?'Haoming Luo (罗昊鸣)':'罗昊鸣（Haoming Luo）'));
 if(process.argv.includes('--check')){
  assert.equal(read(dir+'index.html'),about,'Regenerate '+dir);
 }else{
  mkdirSync(new URL(dir,root),{recursive:true});
  writeFileSync(new URL(dir+'index.html',root),about);
 }
 assert(html.includes('<html lang="'+locale+'">'));
 assert(html.includes('rel="canonical" href="'+url+'"'));
 assert(html.includes('property="og:url" content="'+url+'"'));
 const title=html.match(/<title[^>]*>([^<]+)<\/title>/)[1];
 assert(html.includes('property="og:title" content="'+title+'"'));
 const cover=locale==='en'?'share-en.jpg':'share-zh.jpg';
 assert(html.includes('property="og:image" content="https://agentfem.com/'+cover+'"'));
 assert(statSync(new URL(cover,root)).size>0);
 assert(html.includes('id="lang" href="'+other+'"'));
 const film=html.match(/<video id="filmNative"[^>]*>/)[0];
 assert(!film.includes(' src=')&&film.includes('preload="none"'));
 assert(film.includes('data-en-id="KiW8yl1ZhrI4pa01POneulqNKTVgXM6gNxt5WuKyAjFY"'));
 assert(film.includes('data-zh-id="165hiql9l02hJs7ZbejOVga8aUVppk6HcB02cNoI3Hyck"'));
 const backup=locale==='en'?'https://youtu.be/9WUUBJEE_mE':'https://www.bilibili.com/video/BV1ADUXzfEdh/';
 assert(html.includes('id="filmDirect" href="'+backup+'"'));
 assert(sitemap.includes('<loc>'+url+'</loc>'));
 for(const [lang,suffix] of [['en','/'],['zh-Hans','/zh/'],['x-default','/']]){
  assert(html.includes('rel="alternate" hreflang="'+lang+'" href="https://agentfem.com'+suffix+'"'));
 }
 for(const [,asset] of html.matchAll(/ (?:src|poster|data-still|href)="([^"]+)"/g)){
  if(asset.startsWith('https://')||asset.startsWith('#')||asset===other)continue;
  assert(asset.startsWith('/'),'Use a root-relative asset URL: '+asset);
  const path=asset.slice(1).split(/[?#]/)[0];
  assert(statSync(new URL(path.endsWith('/')?path+'index.html':path,root)).isFile(),asset);
 }

}
const file=new URL('zh/index.html',root);
if(process.argv.includes('--check')){
 assert(read('zh/index.html')===zh,'Out of date: run node tools/localize.mjs');
}else{
 mkdirSync(new URL('zh/',root),{recursive:true});
 writeFileSync(file,zh);
}
console.log('Verified both homepages, '+zh.match(/ data-en="/g).length+' text pairs, shared assets and sitemap.');
