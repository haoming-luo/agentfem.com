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
 assert(ids.has(config.initial));
 for(const c of checks) assert(ids.has(c.project));
 for(const p of projects){
  assert(config.groups[p.slot[0]] && /^[\w-]+$/.test(p.project));
  assert(existsSync(file('benchmarks/downloads/AgentFEM-'+p.project+'.zip')),p.project);
  p.cn=copy[p.project]?.zh[0]||names.get(p.project);
  assert(p.cn,p.project);
  p.rows=checks.filter(c=>c.project===p.project);
  assert.equal(p.rows.length,Number(p.checks_per_platform));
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
  return `<a href="#check-${p.project}" class="spot" style="--x:${50*(+row.left + +row.right)}%;--y:${50*(+row.top + +row.bottom)}%;--w:${100*(row.right-row.left)}%;--h:${100*(row.bottom-row.top)}%;left:${x}%;top:${y}%;width:${Math.min(16,100*(row.right-row.left))}%;height:${Math.min(17,100*(row.bottom-row.top))}%" aria-label="${esc(title)}"><span>${esc(p.project)}</span></a>`;
 }).join('');
}

function value(raw){
 if(raw.startsWith('['))return `<details><summary>${JSON.parse(raw).length} ×</summary>${esc(raw)}</details>`;
 return esc(raw);
}
function detail(p,cfg,t,prefix){
 const {project:id,rows}=p;
 const unit=cfg.units?.[id],limit=cfg.limits?.[id];
 const caption=unit?' ('+unit+')':'';
 const error=(v,r)=>Math.abs(Number(v)/Number(r)-1);
 const vals=c=>{
  const ref=c.mac_expected===c.linux_expected?value(c.mac_expected)
   :'macOS '+value(c.mac_expected)+'Linux '+value(c.linux_expected);
  return '<td>'+ref+'</td><td>'+value(c.mac_actual)+'</td><td>'+value(c.linux_actual)+'</td>';
 };
 const traces=[...new Set(rows.map(c=>c.mac_reference))];
 const format=v=>Number(v.toPrecision(6)).toString();
 const entry=c=>{
  if(!limit)return `<tr><th scope="row">${esc(c.claim)}</th>${vals(c)}<td>${esc(c.mac_criterion)}</td></tr>`;
  const e1=error(c.mac_actual,c.mac_expected),e2=error(c.linux_actual,c.mac_expected);
  assert(e1<limit && e2<limit);
  return `<tr><th scope="row">${esc(c.claim)}</th>${[c.mac_expected,c.mac_actual,c.linux_actual].map(v=>'<td title="'+v+'">'+format(+v)+'</td>').join('')}<td>${(e1*100).toFixed(3)}% / ${(e2*100).toFixed(3)}%</td></tr>`;
 };
 return `<article class="record" id="check-${id}" tabindex="-1">
 <div class="recordtop"><div><small>${p.slot} / ${id}</small><h3>${esc(t(p.title,p.cn))}</h3></div>
 <a href="${prefix}/benchmarks/#${id}">${t('View project','查看工程')} →</a></div>
 <div class="tablebox" tabindex="0" role="region" aria-label="${id}">
 <table><thead><tr><th>${t('Check','判据')}${caption}</th><th>${t('Reference','参考值')}</th><th>macOS</th><th>Linux</th>
 <th>${limit?t('Error','相对误差')+' &lt; '+limit*100+'% · macOS / Linux':t('Criterion','判定条件')}</th></tr></thead>
 <tbody>${rows.map(c=>{
  const labels=[t('Reference','参考值')+caption,'macOS','Linux',limit?t('Error','误差')+' &lt; '+limit*100+'%':t('Criterion','判定条件')];
  if(limit)assert.equal(c.mac_expected,c.linux_expected);
  return entry(c).replace(/<td(?=[ >])/g,()=>'<td data-label="'+labels.shift()+'"');
 }).join('')}</tbody></table></div>
 <details class="trace"><summary>${t('References and run IDs','参考依据与运行编号')}</summary>
 ${traces.map(v=>'<p>'+esc(v)+'</p>').join('')}
 <p>macOS: ${p.mac_run} · Linux: ${p.linux_run}</p>
 <a href="/benchmarks/downloads/AgentFEM-${id}.zip" download>${t('Download project','下载工程')} (ZIP)</a></details></article>`;
}

export function atlas({projects,cfg,t,prefix,base}){
 const group=([letter,label])=>{
  const list=projects.filter(p=>p.slot[0]===letter);
  return `<div class="group"><h3>${t(...label)}</h3>${list.map(p=>`<a href="#check-${p.project}" class="pair" data-project="${p.project}" aria-label="${esc(t(p.title,p.cn))} · ${p.checks_per_platform}"><span>${p.project}</span><i aria-hidden="true">${'<b></b>'.repeat(p.rows.length)}</i><small>${p.rows.length}</small></a>`).join('')}</div>`;
 };
 return `<section class="wide atlas" id="checks" data-initial="${cfg.initial}">
 <div class="atlas-head"><div><h2>${t(cfg.checks+' Scientific Checks',cfg.checks+' 项科学验证')}</h2>
 <p>${t('Select a project to inspect its results. Each pair of dots marks one check passed on both platforms.','选择工程查看结果。每对圆点代表两端都已通过的一项判据。')}</p></div>
 <label class="find" hidden><input type="search" placeholder="${t('Find a project','搜索工程或判据')}" aria-label="${t('Search projects and checks','搜索工程和判据')}"></label></div>
 <div class="key"><span>macOS</span><span>Linux</span><output aria-live="polite"></output></div>
 <div class="matrix">${Object.entries(cfg.groups).map(group).join('')}</div>
 <p class="empty" hidden>${t('No matching projects.','没有符合条件的工程。')} <button>${t('Clear search','清空搜索')}</button></p>
 <div class="records">${projects.map(p=>detail(p,cfg,t,prefix)).join('\n')}</div>
 <div class="datasets"><a href="#checks">${t('Back to projects','返回工程列表')} ↑</a><a href="/${base}Checks.csv" download>${t('All checks','所有判据')} (CSV)</a><a href="/${base}Projects.csv" download>${t('Project index','工程索引')} (CSV)</a></div>
 </section>`;
}
