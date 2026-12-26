function explorer(stats,show,pairIndex){
 const section=$('examples'),intro=section.querySelector('.story'),cloud=$('cloud'),plot=$('plot');
 const controls=$('a').closest('.switch'),ctx=plot.getContext('2d');
 const sorted=stats.map((_,i)=>i).slice(1).sort((a,b)=>stats[a].mass-stats[b].mass);
 const known=new Set([1,2]),pending=new Map();
 let active=1,requested=1,points=[],token=0,failed=false;
 function announce(){
  const row=stats[active];
  const label=(active<=2?(active===1?'A':'B')+' · ':'')+'#'+row.id.slice(-3)+' · '+row.mass.toFixed(4)+'\u00a0kg';
  const text=failed?(zh?'加载失败，请重试':'Could not load. Try again.')
    :requested!==active?(zh?'加载中…':'Loading…'):label;
  if($('design').textContent!==text)$('design').textContent=text;
  $('prev').disabled=requested===sorted[0];$('next').disabled=requested===sorted.at(-1);
 }
 function chart(){
  if(cloud.hidden)return;
  const w=plot.clientWidth,h=plot.clientHeight,d=Math.min(devicePixelRatio||1,2);
  plot.width=w*d;plot.height=h*d;ctx.scale(d,d);
  const x=m=>25+(w-45)*(m-1)/.6,y=v=>h-33-(h-57)*v/18;
  ctx.font='13px system-ui';ctx.textAlign='right';
  for(const val of [4,8,12,16]){
   ctx.strokeStyle='#ffffff1c';ctx.beginPath();ctx.moveTo(25,y(val));ctx.lineTo(w-10,y(val));ctx.stroke();
   ctx.fillStyle='#abbacb';ctx.fillText(val,19,y(val)+4);
  }
  ctx.textAlign='left';ctx.fillText(zh?'平均下沉量 / μm':'Seat deflection / μm',0,15);
  ctx.textAlign='center';
  for(const m of [1,1.2,1.4,1.6])ctx.fillText(m.toFixed(1),x(m),h-7);
  // Reserve a separate line below the lowest marker, even on a 320px phone.
  ctx.textAlign='right';ctx.fillText(zh?'质量 / kg':'Mass / kg',w-5,h-22);
  points=sorted.map(i=>({i,x:x(stats[i].mass),y:y(stats[i].motion)}));
  for(const p of points){
   ctx.beginPath();ctx.arc(p.x,p.y,4,0,Math.PI*2);
   ctx.fillStyle=p.i<=2?'#ffad73':'#67d8ffab';ctx.fill();
  }
  ctx.font='600 12px system-ui';ctx.fillStyle='#ffc49a';
  const current=points.find(p=>p.i===active);
  ctx.beginPath();ctx.moveTo(current.x,h-32);ctx.lineTo(current.x,current.y);ctx.lineTo(24,current.y);
  ctx.strokeStyle='#c6e5ff73';ctx.setLineDash([3,4]);ctx.stroke();ctx.setLineDash([]);
  ctx.beginPath();ctx.arc(current.x,current.y,9,0,Math.PI*2);ctx.strokeStyle='#fff';ctx.lineWidth=2;ctx.stroke();
  for(const {i,x,y} of points)if(i<=2){
   ctx.lineWidth=3;ctx.strokeStyle='#09111f';ctx.strokeText(i===1?'A':'B',x-14,y+4);
   ctx.fillText(i===1?'A':'B',x-14,y+4);
  }
  announce();
 }
 async function choose(i){
  if(!i)return;
  const id=++token;requested=i;failed=false;
  try{
   if(!known.has(i))announce();
   if(!known.has(i)&&!pending.has(i))pending.set(i,shape(i).finally(()=>pending.delete(i)));
   const model=known.has(i)?null:await pending.get(i);
   if(id!==token)return;
   show(i-1,false,model);known.add(i);active=i;chart();
   $('value').textContent=stats[i].motion.toFixed(2)+' μm';
  }catch{
   if(id===token){requested=active;failed=true;announce()}
   return;
  }
  // Store the stable archive ID on this entry only. Exploring by keyboard
  // should never add dozens of stops to the browser's Back stack.
  if(!cloud.hidden&&location.hash==='#designs'&&location.protocol!=='file:'&&
     history.state?.designId!==stats[i].id){
   try{history.replaceState({...history.state,designId:stats[i].id},'')}catch{/* rate-limited history */}
  }
 }
 plot.onclick=e=>{
  const dist=p=>Math.hypot(p.x-e.offsetX,p.y-e.offsetY);
  const best=points.reduce((p,q)=>dist(p)<dist(q)?p:q);
  if(dist(best)<=24)choose(best.i);
 };
 plot.onkeydown=e=>{
  if(e.key==='Home'||e.key==='End'){
   e.preventDefault();choose(e.key==='Home'?sorted[0]:sorted.at(-1));return;
  }
  if(e.key!=='ArrowLeft'&&e.key!=='ArrowRight')return;
  e.preventDefault();choose(sorted[sorted.indexOf(requested)+(e.key==='ArrowLeft'?-1:1)]);
 };
 $('prev').onclick=()=>choose(sorted[sorted.indexOf(requested)-1]);
 $('next').onclick=()=>choose(sorted[sorted.indexOf(requested)+1]);
 function toggle(open,align=true){
  if(section.classList.contains('expanded')===open||!$('explore'))return;
  if($('mesh').getAttribute('aria-pressed')==='true')$(pairIndex()===1?'a':'b').click();
  section.classList.toggle('expanded',open);
  cloud.hidden=!open;intro.hidden=controls.hidden=open;
  $('explore').setAttribute('aria-expanded',open);
  const saved=open&&location.hash==='#designs'&&sorted.find(i=>stats[i].id===history.state?.designId);
  choose(saved||pairIndex());
  if(align){
   (open?$('back'):$('explore')).focus({preventScroll:true});
   if(align==='restore'){
    // The browser restores its saved pixel offset *after* popstate. On a
    // rotated screen that can put the selected model several views away.
    // Realign the explorer once, after restoration, never on ordinary scroll.
    const url=location.href;
    requestAnimationFrame(()=>{
     if(url===location.href&&section.classList.contains('expanded')===open)
      section.scrollIntoView({block:'start',behavior:'instant'});
    });
   }else section.scrollIntoView({block:'start'});
  }
 }
 $('explore').onclick=()=>{
  if(location.protocol!=='file:')history.pushState({designs:true,fromPair:pairIndex()},'','#designs');
  toggle(true);
 };
 let returning=false;
 function closeGrid(){
  if(history.state?.designs&&location.hash==='#designs'){returning=true;history.back()}
  else{
   if(location.hash==='#designs')history.replaceState(null,'','#examples');
   toggle(false);
  }
 }
 $('back').onclick=closeGrid;
 section.addEventListener('keydown',e=>{
  if(e.key==='Escape'&&!cloud.hidden){e.preventDefault();closeGrid()}
 });
 addEventListener('popstate',()=>{
  syncLocale();
  const reopen=location.hash==='#designs';
  const focused=section.contains(document.activeElement);
  const within=focused&&(!location.hash||location.hash==='#examples');
  // Forward navigation can retain keyboard focus on an offscreen canvas.
  // Keep arrow keys for the visible page, not the previous model.
  if(focused&&!within&&!reopen&&!returning){
   const destination=$(location.hash.slice(1));
   if(destination?.matches('main>section')){
    destination.tabIndex=-1;
    destination.focus({preventScroll:true});
   }
  }
  toggle(reopen,reopen||returning||within?'restore':false);
  returning=false;
 });
 if(location.hash==='#designs')toggle(true,false);
 updatePlot=chart;new ResizeObserver(chart).observe(plot);
}
import {viewer} from './fields.js?v=30b71d9179fe';
const $=id=>document.getElementById(id);
const all=s=>document.querySelectorAll(s);
let zh=document.documentElement.lang.startsWith('zh');
const nodes=Array.from(all('[data-cn]'),n=>[n,n.dataset.en??n.textContent]);
const anchors=Array.from(all('[data-zhref]'),n=>[n,n.dataset.enhref??n.getAttribute('href')]);
const labels=Array.from(all('[data-label]'),n=>[n,n.dataset.enlabel??n.getAttribute('aria-label')]);
const alternatives=Array.from(all('[data-alt]'),n=>[n,n.dataset.enalt??n.alt]);
const metadata=Array.from(all('meta[data-content]'),n=>[n,n.dataset.encontent??n.content]);
let onLanguage=()=>{},updatePlot=()=>{};
function translate(){
 document.documentElement.lang=zh?'zh-Hans':'en';
 $('lang').lang=$('lang').hreflang=zh?'en':'zh-Hans';
 for(const [n,en] of metadata)n.content=zh?n.dataset.content:en;
 for(const [n,en] of nodes)n.textContent=zh?n.dataset.cn:en;
 for(const [n,en] of anchors)n.href=zh?n.dataset.zhref:en;
 for(const [n,en] of labels)n.setAttribute('aria-label',zh?n.dataset.label:en);
 for(const [n,en] of alternatives)n.alt=zh?n.dataset.alt:en;
 onLanguage();updatePlot();
}
function syncLocale(){
 if(location.protocol==='file:')return;
 const url=new URL(location.href);
 const path=zh?'/zh/':'/';
 if(url.pathname===path)return;
 url.pathname=path;
 history.replaceState(history.state,'',url);
}
$('lang').onclick=e=>{
 if(e.ctrlKey||e.metaKey||e.altKey||e.shiftKey||e.button!==0)return;
 e.preventDefault();
 // Hold the same section under the header when the preceding copy reflows.
 const edge=document.querySelector('header').offsetHeight;
 const regions=Array.from(all('main>section,footer'));
 const anchored=regions.find(el=>Math.abs(el.getBoundingClientRect().top-edge)<3);
 const current=anchored||regions.find(el=>el.getBoundingClientRect().bottom>(innerHeight+edge)*.5)||regions.at(-1);
 const before=current.getBoundingClientRect().top;
 zh=!zh;
 syncLocale();
 translate();
 const delta=current.getBoundingClientRect().top-before;
 if(Math.abs(delta)>.5)scrollBy({top:delta,behavior:'instant'});
};
// Put the disclosed links directly after the trigger in the mobile tab order.
// CSS reordering alone would send Tab straight past the open menu.
const links=$('links'),hamburger=$('hamburger'),tools=hamburger.parentNode;
const narrow=matchMedia('(max-width:850px)');
function menu(open){
 if(open===links.classList.contains('open'))return;
 links.classList.toggle('open',open);
 hamburger.setAttribute('aria-expanded',open);
 hamburger.firstChild.src=open?'/icons/X.svg':'/icons/Menu.svg';
 if(open)links.scrollTop=0;
}
function navLayout(){
 const inLinks=links.contains(document.activeElement);
 menu(false);
 if(narrow.matches)tools.after(links);else tools.before(links);
 if(inLinks)(narrow.matches?hamburger:links.firstElementChild).focus({preventScroll:true});
}
narrow.addEventListener('change',navLayout);
navLayout();
// Use native hash navigation and focus, but skip the long tour in reverse.
for(const home of all('.brand[href="#home"]'))home.addEventListener('click',e=>{
 if(e.ctrlKey||e.metaKey||e.altKey||e.shiftKey)return;
 document.documentElement.style.scrollBehavior='auto';
 requestAnimationFrame(()=>{
  document.documentElement.style.removeProperty('scroll-behavior');
  if(!matchMedia('(prefers-reduced-motion: reduce)').matches)
   $('home').animate([{opacity:.48},{opacity:1}],{duration:280,easing:'ease-out'});
 });
});
hamburger.onclick=()=>menu(!links.classList.contains('open'));
document.addEventListener('click',e=>{if(!hamburger.contains(e.target))menu(false)});
document.addEventListener('keydown',e=>{
 if(e.key==='Escape'&&links.classList.contains('open')){menu(false);hamburger.focus({preventScroll:true})}
});
document.addEventListener('focusin',e=>{if(!links.contains(e.target)&&e.target!==hamburger)menu(false)});
$('aboutStudies').onclick=()=>$('studies').showModal();
$('closeStudies').onclick=()=>$('studies').close();
const cinema=$('film'),filmNative=$('filmNative'),filmFrame=$('filmFrame');
const filmStatus=$('filmStatus'),filmRetry=$('filmRetry');
let filmTrigger,filmSession;
function filmMessage(message='',action=''){
 $('filmTitle').hidden=!!message;
 filmStatus.hidden=!message;
 filmStatus.textContent=message;
 filmRetry.hidden=!action;
 filmRetry.textContent=action;
}
function stopFilm(restarting=false){
 if(!filmSession)return;
 filmSession.abort();
 filmSession=null;
 if(!restarting&&filmFrame.contains(document.fullscreenElement))document.exitFullscreen().catch(()=>{});
 filmNative.pause();
 filmNative.removeAttribute('src');
 filmNative.load();
 cinema.classList.remove('started');
 filmMessage();
}
function startFilm(){
 const id=zh?filmNative.dataset.zhId:filmNative.dataset.enId;
 const src='https://stream.mux.com/'+id+'.m3u8?redundant_streams=true';
 const session=filmSession=new AbortController();
 const {signal}=session;
 let timer,hls,failed=false;
 function clearWait(){
  clearTimeout(timer);
  timer=null;
 }
 function waiting(){
  if(timer||failed||!filmRetry.hidden)return;
  timer=setTimeout(()=>filmMessage(zh?'加载较慢，可切换到 →':'Slow connection →'),5000);
 }
 function failure(){
  if(signal.aborted||failed)return;
  failed=true;
  clearWait();
  hls?.stopLoad();
  filmMessage(zh?'暂时无法播放':'Playback unavailable',zh?'重试':'Retry');
 }
 function play(){
  if(!filmRetry.hidden)filmMessage();
  waiting();
  filmNative.play().catch(err=>{
   if(signal.aborted||failed||err.name==='AbortError')return;
   if(err.name!=='NotAllowedError')return failure();
   clearWait();
   filmMessage('',zh?'播放':'Play');
  });
 }
 signal.addEventListener('abort',()=>{
  clearWait();
  hls?.destroy();
 });
 filmRetry.addEventListener('click',()=>{
  if(!failed)return play();
  stopFilm(true);
  startFilm();
 },{signal});
 filmNative.addEventListener('error',()=>{if(filmNative.error)failure()},{signal});
 filmNative.addEventListener('playing',()=>{
  clearWait();
  cinema.classList.add('started');
  filmMessage();
 },{signal});
 filmNative.addEventListener('waiting',()=>{if(!filmNative.paused)waiting()},{signal});
 filmNative.addEventListener('pause',()=>{
  if(!failed&&cinema.classList.contains('started')){
   clearWait();
   filmMessage();
  }
 },{signal});
 waiting();
 // Preserve the tap for native HLS on iPhone. Other touch devices can
 // fullscreen the frame so a slow stream never hides the alternate link.
 const touch=matchMedia('(pointer:coarse)').matches;
 const expand=touch&&document.fullscreenEnabled&&filmFrame.requestFullscreen;
 filmNative.playsInline=!touch||!!expand;
 if(filmNative.canPlayType('application/vnd.apple.mpegurl')){
  filmNative.src=src;
  play();
 }else{
  // Load only on demand. This stream has a separate audio rendition.
  import('./vendor/hls-1.6.13/hls.min.js').then(()=>{
   if(signal.aborted)return;
   const Hls=window.Hls;
   if(!Hls.isSupported())return failure();
   // Play the first segment instead of discarding it as a bandwidth probe.
   hls=new Hls({startLevel:-1,testBandwidth:false,abrEwmaDefaultEstimate:800000});
   hls.on(Hls.Events.ERROR,(_,data)=>{if(data.fatal)failure()});
   hls.attachMedia(filmNative);
   hls.loadSource(src);
   play();
  }).catch(failure);
 }
 if(expand&&!document.fullscreenElement)filmFrame.requestFullscreen().catch(()=>{});
}
function openFilm(event){
 if(cinema.open)return;
 filmTrigger=event.currentTarget;
 cinema.showModal();
 // Commit the folded state before revealing it, even on the first click.
 cinema.getBoundingClientRect();
 cinema.classList.add('showing');
 startFilm();
}
async function closeFilm(){
 if(!cinema.classList.contains('showing'))return;
 cinema.classList.remove('showing');
 filmSession?.abort();
 filmNative.pause();
 // Keep the same video frame throughout the reverse transition. No
 // animations to await with reduced motion or an immediate second tap.
 const transitions=cinema.getAnimations().filter(a=>a.transitionProperty);
 if(transitions.length)await Promise.allSettled(transitions.map(a=>a.finished));
 if(!cinema.open||cinema.classList.contains('showing'))return;
 cinema.close();
 stopFilm();
 filmTrigger.focus({preventScroll:true});
}
for(const trigger of all('button[aria-controls="film"]'))trigger.onclick=openFilm;
$('close').onclick=closeFilm;
cinema.oncancel=e=>{e.preventDefault();closeFilm()};
cinema.onclose=()=>{
 if(!cinema.open){
  cinema.classList.remove('showing');
  stopFilm();
 }
};
cinema.onclick=e=>{
 if(e.target!==cinema||!e.detail)return;
 const r=cinema.getBoundingClientRect();
 if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)closeFilm();
};
import {wave} from './wave.js?v=30b71d9179fe';
wave(get).catch(err=>console.error(err));

async function get(url){
 const res=await fetch(new URL(url+'?v=30b71d9179fe',import.meta.url));
 if(!res.ok)throw Error('Could not load '+url);
 return res;
}
async function shape(id){
 const res=await get('shape'+id+'.gz');
 const bytes=new Uint8Array(await res.arrayBuffer());
 return (bytes[0]===31?new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))):new Response(bytes)).json();
}
function choice(ids,update,initial=0){
 const select=i=>{
  ids.forEach((id,j)=>$(id).setAttribute('aria-pressed',i===j));update(i);
 };
 ids.forEach((id,i)=>$(id).onclick=()=>select(i));select(initial);return select;
}
function labLink(href){
 const link=document.createElement('a');
 link.className='link';
 link.href=href;
 link.target='_blank';
 link.rel='noopener';
 return link;
}
function still(c){
 const fig=c.closest('figure');
 if(fig.classList.contains('snapshot'))return;
 fig.classList.add('snapshot');
 if(c.id==='gino')c.style.backgroundImage='url("'+c.dataset.still+'")';
 else{
  // Keep the inline frame until the high resolution replacement is decoded.
  const poster=new Image();
  poster.src=c.dataset.still;
  poster.decode().then(()=>fig.style.setProperty('--poster','url("'+poster.src+'")')).catch(()=>{});
 }
 const note=(el,cn,en)=>{
  const slot=nodes.find(([n])=>n===el);
  if(slot)slot[1]=en;else nodes.push([el,en]);
  el.textContent=zh?cn:en;el.dataset.cn=cn;
 };
 if(c.id==='gino'){
  const section=$('examples');
  section.classList.remove('expanded');$('cloud').hidden=true;
  section.querySelector('.story').hidden=false;
  fig.classList.remove('wire');c.removeAttribute('tabindex');
  const en='Design 039, static displacement field',cn='方案 039 位移场静态图';
  const label=labels.find(([n])=>n===c);
  if(label)label[1]=en;
  c.dataset.label=cn;c.setAttribute('aria-label',zh?cn:en);
  const link=labLink('https://lab.haoming-luo.com/structural-design/');
  note(link,'进入结构设计实验室 ↗','Open the design lab ↗');
  $('explore').replaceWith(link);
  const caption=fig.querySelector('figcaption');
  note(caption,'方案 039 静态图 · 1 kN 载荷下，预测平均下沉量为 13.40 μm。','Design 039 · Static view. Predicted seat deflection at 1 kN: 13.40 μm.');
 }else{
  const tag=fig.querySelector('figcaption').firstElementChild;
  note(tag,tag.dataset.cn+'（静态图）',nodes.find(([n])=>n===tag)[1]+' (still)');
  if(c.id==='cup')$('travel').textContent='40.0 mm';
 }
}
for(const c of all('[data-still]'))c.addEventListener('webglcontextlost',()=>still(c),{once:true});
function near(id,load){
 const el=$(id);
 const ob=new IntersectionObserver(entries=>{
  if(!entries.some(e=>e.isIntersecting))return;
  ob.disconnect();
  const loading=el.parentElement.querySelector('.loadingModel');
  const timer=loading&&setTimeout(()=>{loading.hidden=false},350);
  load().catch(err=>{
   console.error(err);
   if(id==='gino'){still(el);return}
   const figure=el.closest('figure');
   const link=labLink(id==='curve'?'https://lab.haoming-luo.com/material-memory/':'https://lab.haoming-luo.com/structural-design/');
   const en='Preview unavailable. Open the lab instead.';
   link.dataset.cn='预览无法加载，前往实验室查看';
   link.textContent=zh?link.dataset.cn:en;
   nodes.push([link,en]);
   figure.replaceChildren(link);
  }).finally(()=>{
   if(!loading)return;
   clearTimeout(timer);loading.hidden=true;
   el.closest('figure').inert=false;
   $('examples').removeAttribute('aria-busy');
   if($('explore'))$('explore').disabled=false;
  });
 },{rootMargin:'240px'});
 ob.observe(el);
}
let archive;
// One small embedded record keeps the material comparison available even
// when the separately fetched geometry is slow or unreachable.
function series(){return archive??=JSON.parse($('series').textContent)}
if(location.hash==='#designs')$('examples').scrollIntoView({behavior:'instant'});
// When only the bracket's crown has entered, a rotation hint looks like an
// invitation to drag the sheet above it. Wait for the legs to come into view.
const rotationThreshold=.65;
new IntersectionObserver(([entry])=>{
 entry.target.parentElement.classList.toggle('in-view',entry.intersectionRatio>=rotationThreshold);
},{threshold:[0,rotationThreshold]}).observe($('gino'));
near('gino',async()=>{
 const [a,b]=await Promise.all([shape(1),shape(2)]),{stats}=series();
 if($('gino').closest('.snapshot'))return;
 const show=viewer($('gino'),[a,b],32);
 // Keep the starting comparison distinct from the grid's selected point.
 // A reload on design #019 should still return the reader to their original B.
 let pairIndex=location.hash==='#designs'&&history.state?.fromPair===2?2:1;
 const select=choice(['mesh','a','b'],i=>{
  if(i)pairIndex=i;
  show(pairIndex-1,!i);
  $('gino').closest('.model').classList.toggle('wire',!i);
  $('wireA').hidden=!!i||pairIndex!==1;
  $('wireB').hidden=!!i||pairIndex!==2;
  $('value').textContent=stats[pairIndex].motion.toFixed(2)+' μm';
 },pairIndex);
 explorer(stats,show,()=>pairIndex);
 if(location.hash==='#designs'||!show.gpu||pairIndex!==1)return;
 const section=$('examples'),canvas=$('gino'),reduce=matchMedia('(prefers-reduced-motion: reduce)');
 if(reduce.matches||section.contains(document.activeElement))return;
 const events=new AbortController(),opts={signal:events.signal,capture:true};
 let elapsed=0,previous=null,frame=0,visible=false,phase=-1;
 function stop(){
  cancelAnimationFrame(frame);frame=0;observer.disconnect();events.abort();
 }
 function tick(now){
  frame=0;
  if(!visible||document.hidden||$('film').open)return;
  if(section.classList.contains('expanded')||!$('explore'))return stop();
  elapsed+=previous===null?0:Math.min(60,now-previous);previous=now;
  const cycle=elapsed%12100;
  const next=cycle<1650?0:cycle<5550?1:cycle<9800?2:0;
  if(next!==phase){phase=next;select(phase)}
  show.turn(.28*Math.sin(Math.PI*elapsed/12100)**2);
  frame=requestAnimationFrame(tick);
 }
 function sync(){
  previous=null;
  if(!visible||document.hidden||$('film').open){cancelAnimationFrame(frame);frame=0}
  else if(!frame)frame=requestAnimationFrame(tick);
 }
 const observer=new IntersectionObserver(([entry])=>{
  visible=entry.intersectionRatio>=.55;sync();
 },{threshold:[0,.55]});
 for(const type of ['pointerdown','keydown','focusin','click'])section.addEventListener(type,stop,opts);
 reduce.addEventListener('change',()=>{stop();select(pairIndex);show.turn(0)},opts);
 document.addEventListener('visibilitychange',sync,opts);
 $('film').addEventListener('close',sync,opts);
 observer.observe(canvas);
 show(0,true,null,0);
 select(0);
});
import {neural} from './neural.js?v=30b71d9179fe';
near('curve',async()=>{
 const {x,y,pair}=series(),c=$('curve'),ctx=c.getContext('2d'),slider=$('step');
 let index=pair[0],frame=null,last=0,hits=[];
 const brain=$('neural'),signal=neural(brain),reduce=matchMedia('(prefers-reduced-motion: reduce)');
 let timer=0,active=false,storyTime=0,networkTime=0,prior=null,intro=!reduce.matches;
 $('play').dataset.paused=String(!intro);
 const buttons=[$('outward'),$('inward')];
 buttons.forEach((btn,j)=>{
  btn.querySelector('b').textContent=(y[pair[j]]>0?'+':'−')+Math.abs(y[pair[j]]).toFixed(1)+' MPa';
  btn.onclick=()=>{pause();index=pair[j];draw()};
 });
 slider.max=x.length-1;
 const xmin=Math.min(...x),xmax=Math.max(...x),ymax=Math.max(...y.map(Math.abs));
 function draw(){
  const d=Math.min(2,devicePixelRatio||1),w=c.clientWidth,h=c.clientHeight;
  if(!w||!h)return;
  if(c.width!==Math.round(w*d)||c.height!==Math.round(h*d)){c.width=Math.round(w*d);c.height=Math.round(h*d)}
  ctx.setTransform(d,0,0,d,0,0);ctx.clearRect(0,0,w,h);
  const X=v=>18+(w-36)*(v-xmin)/(xmax-xmin),Y=v=>h/2-v*(h/2-24)/ymax;
  hits=x.map((v,i)=>[X(v),Y(y[i])]);
  ctx.strokeStyle='#334250';ctx.lineWidth=1;ctx.beginPath();
  ctx.moveTo(0,Y(0));ctx.lineTo(w,Y(0));ctx.moveTo(X(0),0);ctx.lineTo(X(0),h);ctx.stroke();
  ctx.fillStyle='#b6c5d3';ctx.font='13px system-ui';
  if(h<182)ctx.textAlign='right';
  ctx.fillText(zh?'应力 / MPa':'Stress / MPa',X(0)+(h<182?-8:8),13);
  ctx.textAlign='right';ctx.fillText(zh?'应变 / %':'Strain / %',w-3,h-4);ctx.textAlign='left';
  function trace(end,col,lineWidth){
   ctx.strokeStyle=col;ctx.lineWidth=lineWidth;ctx.lineJoin='round';
   ctx.beginPath();
   for(let i=0;i<=end;i++)ctx.lineTo(X(x[i]),Y(y[i]));
   ctx.stroke();
  }
  ctx.lineCap='round';ctx.lineJoin='round';
  trace(x.length-1,'#56687e',1.8);
  const ink=ctx.createLinearGradient(0,0,w,h);
  ink.addColorStop(0,'#378bff');ink.addColorStop(.6,'#78e9ff');ink.addColorStop(1,'#d2f9ff');
  ctx.shadowColor='#318aff61';ctx.shadowBlur=9*d;
  trace(index,ink,2.6);ctx.shadowBlur=0;
  const dot=(i,r,color)=>{ctx.fillStyle=color;ctx.beginPath();ctx.arc(X(x[i]),Y(y[i]),r,0,2*Math.PI);ctx.fill()};
  // Keep the two same-strain samples discoverable after scrubbing, without
  // suggesting that an unplayed sample is part of the highlighted trace.
  const paired=pair.includes(index)||intro;
  for(const i of pair)if(i!==index){
   dot(i,paired?6:5,paired?'#d6e5fa':'#aec5df');dot(i,3.5,'#0d1c30');
  }
  if(paired){
   ctx.setLineDash([3,5]);ctx.strokeStyle='#ffad73cc';ctx.lineWidth=1;ctx.beginPath();
   for(const i of pair)ctx.lineTo(...hits[i]);
   ctx.stroke();ctx.setLineDash([]);
   ctx.font='550 '+(w<420?13:15)+'px system-ui';
   for(const i of pair){
    const [px,py]=hits[i],sign=y[i]>0?1:-1;
    const label=zh?(sign>0?'拉':'压'):(sign>0?'Tension':'Compression');
    ctx.fillStyle=i===index?'#ffbe8b':'#dde8f7';
    ctx.textAlign='right';
    ctx.lineWidth=4;ctx.strokeStyle='#0a1424';
    const ty=py-(w<420?10:13);
    ctx.strokeText(label,px-13,ty);ctx.fillText(label,px-13,ty);
   }
  }
  dot(index,14,'#ffad7330');dot(index,6,'#ffad73');
  buttons.forEach((btn,j)=>btn.setAttribute('aria-pressed',String(index===pair[j])));
  $('strain').textContent=x[index].toFixed(3)+'%';$('stress').textContent=y[index].toFixed(1)+' MPa';
  paintNetwork();
  slider.value=index;slider.style.setProperty('--played',100*index/(x.length-1)+'%');
  slider.setAttribute('aria-valuetext',$('strain').textContent+', '+$('stress').textContent);
 }
 function pause(){
  intro=false;
  $('play').dataset.paused='true';
  if(frame===null)return;
  cancelAnimationFrame(frame);frame=null;$('play').dataset.paused='true';
 }
 function advance(time){
  // 30 recorded steps per second. Carry fractional time across frames rather
  // than rounding to the refresh interval. Never invent stress samples.
  const count=Math.floor(Math.max(0,time-last)*.03);
  if(count){
   last+=count/.03;
   index=Math.min(x.length-1,index+count);
   draw();
  }
  if(index>=x.length-1)pause();else frame=requestAnimationFrame(advance);
 }
 $('play').onclick=()=>{
  if(intro||frame!==null)return pause();
  if(index>=x.length-1){index=0;draw()}
  last=performance.now();
  $('play').dataset.paused='false';frame=requestAnimationFrame(advance);
 };
 // Grab the current step before the running playhead can slide away.
 slider.onpointerdown=pause;
 slider.oninput=()=>{pause();index=+slider.value;draw()};
 c.onclick=e=>{
  if(!hits.length)return;
  const dist=i=>Math.hypot(hits[i][0]-e.offsetX,hits[i][1]-e.offsetY);
  const marker=dist(pair[0])<=dist(pair[1])?pair[0]:pair[1];
  const best=dist(marker)<=(e.pointerType==='touch'?20:10)?marker
    :hits.reduce((a,_,i)=>dist(i)<dist(a)?i:a,0);
  if(dist(best)>32)return;
  pause();index=best;draw();
 };
 function paintNetwork(){
  signal({step:index,x,y,pair,zh,time:networkTime,reduced:reduce.matches});
 }
 function animate(now){
  timer=0;
  if(!active||reduce.matches||document.hidden||$('film').open)return;
  const dt=prior===null?0:Math.min(60,now-prior);prior=now;
  if(intro||frame!==null){storyTime+=dt;networkTime+=dt}
  if(intro){
   // Follow the recorded steps in order, holding the two equal-strain points.
   const run=storyTime%9700;
   const next=run<400?pair[0]:run<2100?pair[0]+Math.round((pair[1]-pair[0])*(run-400)/1700)
     :run<2500?pair[1]:run<6000?pair[1]+Math.round((x.length-1-pair[1])*(run-2500)/3500)
     :run<6200?x.length-1:Math.round(pair[0]*(run-6200)/3500);
   if(next!==index){index=next;draw()}
  }
  paintNetwork();
  timer=requestAnimationFrame(animate);
 }
 function sync(){
  cancelAnimationFrame(timer);prior=null;
  if(!active||document.hidden||$('film').open){
   if(frame!==null)pause();
  }else if(!reduce.matches)timer=requestAnimationFrame(animate);
 }
 reduce.addEventListener('change',()=>{intro=false;pause();draw();sync()});
 document.addEventListener('visibilitychange',sync);
 $('film').addEventListener('toggle',sync);
 new ResizeObserver(draw).observe(c);new ResizeObserver(paintNetwork).observe(brain);
 onLanguage=draw;draw();
 new IntersectionObserver(([e])=>{active=e.intersectionRatio>=.46;sync()},{threshold:[0,.46]}).observe(c);
});
import {forming} from './forming.js?v=30b71d9179fe';
forming(get,still);
import {motion} from './motion.js?v=30b71d9179fe';
motion();
import {landmark} from './physics.js?v=30b71d9179fe';
import {dragon} from './dragon.js?v=30b71d9179fe';
import {pavilion} from './pavilion.js?v=30b71d9179fe';
function paintPedal(canvas,video){
 if(video.readyState<2)return;
 const g=canvas.getContext('2d',{willReadFrequently:true}),d=Math.min(2.5,devicePixelRatio||1);
 const w=Math.round(canvas.clientWidth*d),h=Math.round(canvas.clientHeight*d);
 const k=Math.floor(video.currentTime*8);
 if(!w||!h||(w===canvas.width&&h===canvas.height&&k===paintPedal.last))return;
 paintPedal.last=k;
 canvas.width=w;canvas.height=h;
 const s=Math.min(w/600,h/420),cx=w/2,cy=h/2;
 g.setTransform(s,0,0,s,cx-300*s,cy-210*s);
 // One recorded frame, two cameras. Dissolve the assembly into the near lug.
 g.drawImage(video,714,1,670,478,131,47,456,325);
 g.globalCompositeOperation='destination-in';
 const mask=g.createLinearGradient(209,0,384,0);
 mask.addColorStop(0,'transparent');mask.addColorStop(1,'white');
 g.fillStyle=mask;g.fillRect(0,0,600,420);
 g.globalCompositeOperation='source-over';
 g.drawImage(video,49,24,478,916,25,18,200,384);
 const img=g.getImageData(0,0,w,h),p=img.data;
 for(let i=0;i<p.length;i+=4){
  const X=(i/4%w-cx)/s+300,Y=(Math.floor(i/4/w)-cy)/s+210;
  if(X<224&&(Y>397||(Y>355&&X<115))){p[i+3]=0;continue}
  const r=p[i],b=p[i+2],v=p[i+1];
  const alpha=Math.max(0,Math.min(1,(Math.max(r-10,v-17,b-26)-3)*.095));
  p[i+3]*=alpha;
  if(!p[i+3])continue;
  if(X>224){
   if(Y>369||Y<48){p[i+3]=0;continue}
   const edge=Math.max(0,Math.min(1,(Y-48)/56,(369-Y)/52));
   const fade=Math.min(1,Math.max(0,(X-224)/96));
   p[i+3]*=edge*edge*(3-2*edge)*fade;
   if(r>v*1.4){
    p[i]=255;p[i+1]=Math.min(216,66+.44*r);p[i+2]=57;
   }else{
    const key=.68+.48*Math.exp(-(((X-433+.32*(Y-196))/75)**2))+.25*Math.cos(Y/67);
    p[i]=r*key;p[i+1]=v*key*1.28;p[i+2]=b*(.52+key*.86);
   }
  }else if(b>r*1.1){
   p[i]=r*1.3;p[i+1]=v*1.68;p[i+2]=b*2;
  }else if(Math.abs(r-v)<13){
   p[i]=r*1.29;p[i+1]=v*1.45;p[i+2]=b*1.58;
  }
 }
 g.putImageData(img,0,0);
 const bloom=g.createRadialGradient(430,208,12,430,208,190);
 bloom.addColorStop(0,'#368eff45');bloom.addColorStop(1,'#1656ab00');
 g.globalCompositeOperation='destination-over';g.fillStyle=bloom;g.fillRect(0,0,600,420);
 g.globalCompositeOperation='source-over';
}
const rail=document.querySelector('.rail'),atlas=rail.parentElement;
const preference=matchMedia('(prefers-reduced-motion: reduce)');
const control=$('atlasPlay'),clip=$('pedalFilm'),filmLayer=$('film');
const cards=[...rail.querySelectorAll('.scene')],art=cards.map(el=>el.querySelector('canvas'));
let paused=preference.matches,shown=false,clock=0,last=null,raf=0,scatter=null;
let offset=0,slide=null,drag=null,slot=0,columns=4,painted=-100,pedalLive=false;
const playing=()=>shown&&!document.hidden&&!paused&&!filmLayer.open&&!$('studies').open;
const mod=n=>(n%cards.length+cards.length)%cards.length;
function pedalPlayback(on){
 if(on===pedalLive)return;
 pedalLive=on;
 if(!on){clip.pause();return}
 clip.playbackRate=1.55;
 clip.play().catch(()=>{if(pedalLive&&clip.readyState)clip.currentTime=9});
}
// Each original canvas is recycled only after it has completely left the mask.
// Positions are in units of one subject; resizing doesn't reset the sequence.
function place(draw){
 const moving=playing();
 let pedalVisible=false;
 for(let k=0;k<cards.length;k++){
  const center=columns<2?(columns-1)/2:0;
  const x=mod(k-offset+1.5)-1.5+center;
  const coverage=Math.min(1,1+x,columns-x);
  cards[k].lastElementChild.style.opacity=String(Math.max(0,Math.min(1,(coverage-.43)/.48)));
  cards[k].style.transform='translate3d('+(x*100).toFixed(4)+'%,0,0)';
  if(x<-1.17||x>columns+.17)continue;
  if(k===4)pedalVisible=true;
  if(!draw)continue;
  const t=clock/[7200,5600,5200,5100,8000,6500,7500,6200][k]%1;
  if(k===3)scatter?.(t);
  else if(k===4)paintPedal(art[k],clip);
  else if(k===6)pavilion(art[k],t);
  else landmark(art[k],k,t,dragon);
 }
 pedalPlayback(moving&&pedalVisible);
}
function animateAtlas(now){
 raf=0;
 if(!playing()&&!slide)return;
 const dt=last===null?0:Math.min(65,now-last);last=now;
 if(playing())clock+=dt;
 if(slide){
  slide.ms+=dt;
  const u=Math.min(1,slide.ms/540);
  offset=slide.from+(slide.to-slide.from)*u*u*(3-2*u);
  if(u===1)slide=null;
 }else if(!drag)offset=mod(offset+dt/4900);
 const paint=now-painted>=32||!playing();
 place(paint);if(paint)painted=now;
 if(playing()||slide)raf=requestAnimationFrame(animateAtlas);
}
function syncGallery(){
 cancelAnimationFrame(raf);raf=0;last=null;
 control.dataset.paused=String(paused);
 if(!shown||document.hidden||filmLayer.open||$('studies').open)slide=null;
 place(true);
 if(playing()||slide)raf=requestAnimationFrame(animateAtlas);
}
function nudge(dir){
 const from=offset,to=(slide?slide.to:Math.round(offset))+dir;
 if(preference.matches)offset=mod(to);
 else slide={from,to,ms:0};
 syncGallery();
}
atlas.querySelector('.left').onclick=()=>nudge(-1);
atlas.querySelector('.right').onclick=()=>nudge(1);
rail.onpointerdown=e=>{
 if(!e.isPrimary||e.button!==0)return;
 slide=null;drag={id:e.pointerId,x:e.clientX,at:offset};rail.setPointerCapture(e.pointerId);
};
rail.onpointermove=e=>{
 if(drag?.id!==e.pointerId||!slot)return;
 offset=mod(drag.at+(drag.x-e.clientX)/slot);place(true);
};
rail.onlostpointercapture=()=>{drag=null;if(paused&&columns<2)nudge(0)};
control.onclick=()=>{
 paused=!paused;
 slide=paused&&columns<2&&!preference.matches?{from:offset,to:Math.round(offset),ms:0}:null;
 syncGallery();
};
clip.muted=true;clip.loop=true;
clip.addEventListener('loadeddata',()=>{
 if(paused&&preference.matches)clip.currentTime=10.5;
 paintPedal(art[4],clip)
});
clip.addEventListener('seeked',()=>paintPedal(art[4],clip));
new ResizeObserver(()=>{
 slot=cards[0].offsetWidth;
 columns=rail.clientWidth/(slot||1);
 place(true);
}).observe(rail);
preference.addEventListener('change',()=>{paused=preference.matches;slide=null;syncGallery()});
document.addEventListener('visibilitychange',syncGallery);
filmLayer.addEventListener('toggle',syncGallery);
$('studies').addEventListener('toggle',syncGallery);
new IntersectionObserver(([entry])=>{
 shown=entry.isIntersecting;
 if(shown&&clip.preload==='none'){clip.preload='auto';clip.load()}
 syncGallery();
}).observe(rail);
wave(get,true).then(paint=>{scatter=paint;place(true)}).catch(err=>console.warn('Scattering study:',err));
syncGallery();
