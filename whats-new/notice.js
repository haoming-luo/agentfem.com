import releases from './dates.js';

const fortnight=14*24*60*60*1000;
const note=document.createElement('a');
note.className='releaseNote';
let timer;
function refresh(){
 clearTimeout(timer);
 const now=Date.now();
 const active=releases.find(([,start])=>start<=now && now<start+fortnight);
 if(active){
  const [version]=active;
  const zh=document.documentElement.lang.startsWith('zh');
  note.href=(zh?'/zh':'')+'/whats-new/'+version+'/';
  note.textContent=zh?'AgentFEM '+version+' 新版亮点 →':"What's new in AgentFEM "+version+" →";
  if(!note.isConnected)document.querySelector('.heroText').prepend(note);
 }else note.remove();
 const next=releases.flatMap(([,start])=>[start,start+fortnight]).filter(t=>t>now);
 if(next.length)timer=setTimeout(refresh,Math.min(Math.min(...next)-now,2147483647));
}
refresh();
// The home page switches language in place, without reloading this module.
new MutationObserver(refresh).observe(document.documentElement,{attributeFilter:['lang']});
window.addEventListener('pageshow',refresh);
document.addEventListener('visibilitychange',refresh);
