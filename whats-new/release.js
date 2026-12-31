const $=s=>document.querySelector(s);
const all=s=>[...document.querySelectorAll(s)];
const zh=document.documentElement.lang.startsWith('zh');
const atlas=$('.atlas');
if(atlas){
 const pairs=all('.pair'),records=all('.record'),field=$('.find input');
 const ids=new Map(pairs.map(link=>[link.hash,link]));
 const terms=pairs.map((link,i)=>[link.dataset.project,link.closest('.group').querySelector('h3').textContent,
  records[i].querySelector('h3').textContent,...Array.from(records[i].querySelectorAll('tbody th'),th=>th.textContent)].join(' ').toLowerCase());
 function select(hash){
  const active=ids.get(hash)||ids.get('#check-'+atlas.dataset.initial);
  for(const link of pairs){
   const chosen=link===active;
   if(chosen)link.setAttribute('aria-current','true');
   else link.removeAttribute('aria-current');
   document.getElementById(link.hash.slice(1)).hidden=!chosen;
  }
  $('#lang').hash=location.hash;
 }
 function filter(){
  const term=field.value.toLowerCase().trim();
  pairs.forEach((link,i)=>link.hidden=!terms[i].includes(term));
  all('.group').forEach(group=>group.hidden=!group.querySelector('.pair:not([hidden])'));
  const hits=pairs.filter(p=>!p.hidden);
  $('.key output').textContent=hits.length+' / '+pairs.length;
  $('.empty').hidden=!!hits.length;
  $('.records').hidden=!hits.length;
  if(hits.length&&!hits.includes($('.pair[aria-current]')))select(hits[0].hash);
 }
 $('.find').hidden=false;
 field.oninput=filter;
 $('.empty button').onclick=()=>{field.value='';filter();field.focus()};
 field.onkeydown=e=>{if(e.key==='Enter')$('.pair:not([hidden])')?.click()};
 function go(hash){
  if(ids.get(hash)?.hidden){field.value='';filter()}
  select(hash);
  if(ids.has(hash)){
   const el=document.getElementById(hash.slice(1));
   el.focus({preventScroll:true});
   el.scrollIntoView({block:'start',behavior:'instant'});
  }
 }
 for(const a of [...pairs,...all('.spot')]){
  a.addEventListener('click',e=>{
   if(e.metaKey||e.ctrlKey||e.altKey||e.shiftKey)return;
   e.preventDefault();
   if(location.hash!==a.hash)history.pushState(null,'',a.hash);
   go(a.hash);
  });
 }
 addEventListener('hashchange',()=>go(location.hash));
 for(const a of all('.spot'))if(a.hash==='#check-'+$('.models').dataset.focus)a.classList.add('focus-model');
 go(location.hash);
 filter();
}
const video=$('.screening video');
if(video){
 const buttons=all('.chapters button');
 $('.chapters').hidden=false;
 let attempted=false;
 const play=()=>video.play().catch(()=>{}); // Native controls remain available.
 const update=()=>{
  const current=buttons.filter(b=>Number(b.dataset.start)<=video.currentTime).pop();
  buttons.forEach(b=>b.setAttribute('aria-pressed',String(b===current)));
 };
 buttons.forEach(b=>b.onclick=()=>{
  attempted=true;
  const seek=()=>{video.currentTime=Number(b.dataset.start);update()};
  if(video.readyState)seek();else video.addEventListener('loadedmetadata',seek,{once:true});
  play();
 });
 video.addEventListener('timeupdate',update);
 video.addEventListener('play',()=>attempted=true);
 update();
 if('IntersectionObserver' in window)new IntersectionObserver(([entry])=>{
  if(!entry.isIntersecting)video.pause();
  else if(entry.intersectionRatio>=.35&&!attempted&&!matchMedia('(prefers-reduced-motion: reduce)').matches){
   attempted=true; play();
  }
 },{threshold:[0,.35]}).observe(video);
}
const copy=$('#copyPrompt');
if(copy){
 copy.hidden=false;
 const label=copy.textContent;
 copy.onclick=async()=>{
  const text=$('#prompt');
  try{
   await navigator.clipboard.writeText(text.textContent);
   copy.textContent=zh?'已复制':'Copied';
  }catch{
   getSelection().selectAllChildren(text);
   copy.textContent=zh?'已选中，请复制':'Selected · Copy manually';
  }
  setTimeout(()=>copy.textContent=label,2500);
 };
}
