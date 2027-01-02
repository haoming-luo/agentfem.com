const zh=document.documentElement.lang.startsWith('zh');
const status=document.querySelector('.status');
let hideTimer;
function tell(text){
 clearTimeout(hideTimer);
 status.textContent=text;
 hideTimer=setTimeout(()=>{status.textContent=''},3400);
}
for(const button of document.querySelectorAll('[data-copy]')){
 button.hidden=false;
 button.addEventListener('click',async()=>{
  const text=document.getElementById(button.dataset.copy);
  try{
   await navigator.clipboard.writeText(text.textContent);
   tell(zh?'已复制，请粘贴给 AI 智能体':'Copied. Paste the prompt into your AI agent.');
  }catch{
   const details=text.closest('details');
   if(details)details.open=true;
   text.focus();
   const range=document.createRange();
   range.selectNodeContents(text);
   window.getSelection().removeAllRanges();
   window.getSelection().addRange(range);
   tell(zh?'请手动复制选中的文本':'Please copy the selected text manually.');
  }
 });
}
const filter=document.querySelector('.find input');
if(filter){
 const guides=[...document.querySelectorAll('[data-search]')];
 filter.parentNode.hidden=false;
 filter.addEventListener('input',()=>{
  const words=filter.value.trim().toLowerCase().split(/\s+/);
  for(const a of guides){
   const terms=(a.textContent+' '+a.dataset.search).toLowerCase();
   a.hidden=!words.every(word=>terms.includes(word));
  }
  document.querySelector('.topics [role=status]').hidden=guides.some(a=>!a.hidden);
 });
}

const loads=document.querySelector('.beam .loads');
if(loads){
 const {beamPaths}=await import('./beam.mjs');
 const reduced=matchMedia('(prefers-reduced-motion: reduce)');
 const value=document.querySelector('.beam output b');
 const parts=['outline','surface','grid','arrow'].map(id=>document.getElementById(id));
 let load=1,frame;
 function render(next){
  load=next;
  const paths=beamPaths(load);
  for(const part of parts)part.setAttribute('d',part.id==='surface'?paths.outline:paths[part.id]);
 }
 loads.addEventListener('click',event=>{
  const choice=event.target.closest('button');
  if(!choice||choice.getAttribute('aria-pressed')==='true')return;
  for(const button of loads.children)button.setAttribute('aria-pressed',button===choice);
  const from=load,to=Number(choice.dataset.load),start=performance.now();
  // Template reference value in mm. Only the illustration is interpolated.
  value.textContent=(.4274*to).toFixed(4);
  cancelAnimationFrame(frame);
  if(reduced.matches)return render(to);
  function draw(now){
   const u=Math.max(0,(now-start)/540);
   if(u>=1)return render(to);
   render(from+(to-from)*u*u*(3-2*u));
   frame=requestAnimationFrame(draw);
  }
  frame=requestAnimationFrame(draw);
 });
 loads.hidden=false;
}
