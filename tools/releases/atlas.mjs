import assert from 'node:assert/strict';
import {readFileSync,existsSync} from 'node:fs';
import {copy} from '../benchmark-copy.mjs';

const file = path => new URL('../../'+path,import.meta.url);
const read = path => readFileSync(file(path),'utf8');
const names = new Map(read('tools/benchmark-topics.txt').trim().split(/\r?\n/).map(s=>{
 const [id,,name]=s.split('|'); return [id,name];
}));

// The release exports contain one record per line, including quoted array fields.
function rows(path){
 const [first,...lines]=read(path).trim().split(/\r?\n/);
 const keys=first.split(',');
 return lines.map(line=>{
  const cells=[...(','+line).matchAll(/,(?:"((?:[^"]|"")*)"|([^,]*))/g)]
    .map(m=>m[1]?.replaceAll('""','"')??m[2]);
  assert.equal(cells.length,keys.length,path+': unexpected column count');
  return Object.fromEntries(keys.map((k,i)=>[k,cells[i]]));
 });
}
export const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
export function evidence(base,config){
 const projects=rows(base+'Projects.csv'), checks=rows(base+'Checks.csv');
 const ids=new Set(projects.map(p=>p.project));
 assert.equal(ids.size,config.projects);
 assert.equal(projects.length,ids.size);
 assert.equal(checks.length,config.checks);
 assert.equal(new Set(checks.map(c=>c.mark)).size,checks.length);
 for(const c of checks) assert(ids.has(c.project));
 for(const p of projects){
  assert(config.groups[p.slot[0]] && /^[\w-]+$/.test(p.project));
  assert(existsSync(file('benchmarks/downloads/AgentFEM-'+p.project+'.zip')),p.project);
  p.cn=copy[p.project]?.zh[0]||names.get(p.project);
  assert(p.cn,p.project);
  p.rows=checks.filter(c=>c.project===p.project);
  assert.equal(p.rows.length,Number(p.checks_per_platform));
  const limit=config.limits?.[p.project];
  if(limit)for(const row of p.rows)for(const os of ['mac','linux']){
   assert.equal(row.mac_expected,row.linux_expected);
   assert(Math.abs(row[os+'_actual']/row[os+'_expected']-1)<limit,row.mark);
  }
  for(const c of p.rows){
   assert(c.mark.startsWith(p.slot+'-'));
   for(const os of ['mac','linux']){
    assert.equal(c[os+'_run'],p[os+'_run']);
    assert.equal(c[os+'_status'],'passed',c.mark);
   }
   for(const key of ['criterion','reference'])assert.equal(c['mac_'+key],c['linux_'+key],c.mark+' '+key);
  }
 }
 return projects;
}

export function artwork(base,hero,projects,t){
 const image=`<img fetchpriority="high" src="/${base}${hero.file}" alt="${esc(t(...hero.alt))}" ${hero.sizes?`srcset="${hero.sizes.map(([f,w])=>'/'+base+f+' '+w+'w').join(', ')}" sizes="(max-width: 850px) 94vw, 50vw"`:''}>`;
 if(!hero.positions)return image;
 return image+rows(base+hero.positions).map(row=>{
  const p=projects.find(p=>p.project===row.project);
  const x=row.anchorX*100,y=row.anchorY*100;
  assert(p&&x>=0&&x<=100&&y>=0&&y<=100);
  const title=t(p.title,p.cn);
  return `<a href="#check-${p.project}" class="spot${p.project===hero.focus?' focus-model':''}" style="--x:${50*(+row.left + +row.right)}%;--y:${50*(+row.top + +row.bottom)}%;--w:${100*(row.right-row.left)}%;--h:${100*(row.bottom-row.top)}%;left:${x}%;top:${y}%;width:${Math.min(16,100*(row.right-row.left))}%;height:${Math.min(17,100*(row.bottom-row.top))}%" aria-label="${esc(title)}"><span>${esc(title)}</span></a>`;
 }).join('');
}

export function atlas({projects,cfg,t}){
 const assets=new Map(JSON.parse(read('tools/benchmarks.json')).map(p=>[p.id,p]));
 const group=([letter,label])=>{
  const list=projects.filter(p=>p.slot[0]===letter);
  const count=list.reduce((n,p)=>n+p.rows.length,0);
  const row=p=>{
   const {poster}=assets.get(p.project);
   assert(existsSync(file('benchmarks/'+poster)),poster);
   const title=esc(t(p.title,p.cn));
   return `<button class="pair" id="check-${p.project}" data-still="/benchmarks/${poster}" aria-haspopup="dialog" aria-label="${title} · ${p.rows.length}">
    <span>${p.project}</span><i aria-hidden="true">${'<b></b>'.repeat(p.rows.length)}</i><small>${p.rows.length}</small></button>`;
  };
  return `<div class="group"><h3>${t(...label)}</h3>${list.map(row).join('')}<strong>${count}</strong></div>`;
 };
 return `<section class="wide atlas" id="checks">
 <div class="atlas-head"><h2>${t('Verification at a Glance','跨平台验证图谱')}</h2>
 <div class="key"><span>macOS</span><span>Linux</span></div></div>
 <div class="matrix">${Object.entries(cfg.groups).map(group).join('')}</div>
 <dialog class="still" aria-label="${t('Simulation preview','仿真预览')}"><button aria-label="${t('Close','关闭')}">×</button></dialog>
 </section>`;
}
