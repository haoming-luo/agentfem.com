// A beat is measured from the untransformed box, not its moving child.
// Enter and leave depend on visible distance, not wheel velocity or timers.
export function motion(){
 const reduce=matchMedia('(prefers-reduced-motion: reduce)');
 const head=document.querySelector('header');
 const stages=Array.from(document.querySelectorAll('main>section,footer'));
 let width=innerWidth,place;
 // A viewport turn can change the length of the whole page. Remember what
 // was being read, not the old pixel offset or the last URL fragment.
 function remember(limit){
  if(width!==innerWidth)return;
  if(scrollY<=1){place={edge:'top'};return}
  if(scrollY+innerHeight>=document.documentElement.scrollHeight-1){place={edge:'bottom'};return}
  const mid=(innerHeight+limit)/2;
  for(const el of stages){
   const rect=el.getBoundingClientRect();
   if(!rect.height)continue;
   if(Math.abs(rect.top-limit)<3){place={el,anchor:true};return}
   if(rect.bottom>=mid){place={el,ratio:clamp((mid-rect.top)/rect.height)};return}
  }
 }
 function reframe(){
  if(innerWidth===width)return;
  width=innerWidth;
  if(!place)return;
  let top=0;
  if(place.el){
   const rect=place.el.getBoundingClientRect(),limit=head.offsetHeight;
   const offset=place.anchor?limit:(innerHeight+limit)/2-place.ratio*rect.height;
   top=scrollY+rect.top-offset;
  }else if(place.edge==='bottom')top=document.documentElement.scrollHeight;
  if(Math.abs(scrollY-top)>1)scrollTo({top,behavior:'instant'});
 }
 const clamp=x=>Math.max(0,Math.min(1,x));
 const smooth=x=>{const k=clamp(x);return k*k*(3-2*k)};
 const beats=Array.from(document.querySelectorAll('[data-motion]'),el=>({
  el,lag:Number(el.dataset.lag||0),field:el.dataset.motion==='field',
  veil:el.dataset.motion==='field'||el.matches('.story,.heroText'),prev:null,cut:null
 }));
 let ticket=0;
 function request(){if(!ticket)ticket=requestAnimationFrame(render)}
 function render(){
  ticket=0;
  const limit=head.offsetHeight,H=Math.max(1,innerHeight-limit);
  remember(limit);
  // First read geometry, then write only the beats which have changed.
  const rects=beats.map(({el})=>el.getBoundingClientRect());
  beats.forEach((beat,i)=>{
   const {el,lag,field}=beat,{top,bottom,height}=rects[i];
   if(!height)return;
   const travel=Math.min(H*.26,height*.68,195);
   const enter=1-smooth((innerHeight-top-lag*travel)/travel);
   // A surface should dissolve *into* the header, not leave a hard, bright
   // section cut and a lone caption above the next model. Track its own box.
   if(beat.veil){
    const cut=reduce.matches||bottom<=limit?null:Math.round(limit-top);
    const edge=cut!==null&&cut>0?cut:null;
    if(beat.cut!==edge){
     el.toggleAttribute('data-veiled',edge!==null);
     if(edge===null)el.style.removeProperty('--cut');
     else el.style.setProperty('--cut',edge+'px');
     beat.cut=edge;
    }
   }
   const leave=field?1-smooth(((bottom-limit)/height-.21)/.47)
                    :1-smooth((bottom-limit)/Math.min(travel,.19*H));
   const phase=reduce.matches?0:Math.round((enter-leave)*1000)/1000;
   if(phase===beat.prev)return;
   beat.prev=phase;
   if(!phase){
    el.style.removeProperty('--shift');
    el.style.removeProperty('--fade');
    el.style.removeProperty('--edge');
    el.removeAttribute('data-crossing');
    if(field)el.removeAttribute('data-departing');
    return;
   }
   el.setAttribute('data-crossing','');
   if(field)el.toggleAttribute('data-departing',phase<0);
   el.style.setProperty('--shift',String(phase));
   el.style.setProperty('--fade',String(1-Math.abs(phase)));
   el.style.setProperty('--edge',(128*(1-Math.abs(phase)) - 1)+'%');
  });
 }
 const resize=new ResizeObserver(request);
 for(const {el} of beats)resize.observe(el);
 resize.observe(document.body);
 addEventListener('resize',reframe,true);
 addEventListener('resize',request);
 addEventListener('scroll',request,{passive:true});
 addEventListener('pageshow',request);
 reduce.addEventListener('change',request);
 render();
}
