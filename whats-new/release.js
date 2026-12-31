const $=s=>document.querySelector(s);
const all=s=>[...document.querySelectorAll(s)];
const still=$('.still');
if(still){
 // Load only the chosen still. The atlas itself uses no media requests.
 function preview(row){
  if(!row)return;
  const image=new Image();
  image.alt=row.getAttribute('aria-label').split(' · ')[0];
  image.src=row.dataset.still;
  still.append(image);
  still.showModal();
 }
 still.onclick=()=>still.close();
 still.onclose=()=>still.querySelector('img')?.remove();
 for(const row of all('.pair'))row.onclick=()=>preview(row);
 for(const spot of all('.spot'))spot.onclick=e=>{
  e.preventDefault();
  preview(document.getElementById(spot.hash.slice(1)));
 };
}
const video=$('.screening video');
if(video){
 const buttons=all('.chapters button');
 $('.chapters').hidden=false;
 const update=()=>{
  const current=buttons.filter(b=>Number(b.dataset.start)<=video.currentTime).pop();
  buttons.forEach(b=>b.setAttribute('aria-pressed',String(b===current)));
 };
 buttons.forEach(b=>b.onclick=()=>{
  video.currentTime=Number(b.dataset.start);
  video.play().catch(()=>{}); // Native controls remain available.
  update();
 });
 video.addEventListener('timeupdate',update);
 update();
 if('IntersectionObserver' in window)new IntersectionObserver(([entry])=>{
  if(!entry.isIntersecting)video.pause();
 }).observe(video);
}
