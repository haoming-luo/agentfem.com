const modal=document.querySelector('dialog')
const title=modal.querySelector('h2'),content=modal.querySelector('.content')
const reduced=matchMedia('(prefers-reduced-motion: reduce)')
const cn=document.documentElement.lang.startsWith('zh')
let active,transition,closing=false
function animate(reverse){
 transition?.cancel()
 if(reduced.matches)return
 const r=active.getBoundingClientRect(),m=modal.getBoundingClientRect()
 const x=r.left+r.width/2-m.left-m.width/2
 const y=Math.max(-innerHeight/2,Math.min(innerHeight/2,r.top+r.height/2-m.top-m.height/2))
 const frames=[{transform:'translate('+x*.22+'px,'+y*.22+'px) scale(.85)',opacity:0},
 {transform:'none',opacity:1}]
 transition=modal.animate(reverse?frames.reverse():frames,{
 duration:reverse?195:325,easing:reverse?'cubic-bezier(.4,0,.8,.4)':'cubic-bezier(.18,.82,.19,1)'})
 return transition.finished.catch(()=>{})
}
function show(d){
 if(!d||closing)return
 active=d.querySelector('summary')
 const hash='#'+d.id
 title.textContent=d.querySelector('h2').textContent
 modal.querySelector('a').href=document.querySelector('#swap').href+hash
 content.replaceChildren(d.querySelector('.spread').cloneNode(true))
 const button=content.querySelector('button'),img=button.querySelector('img'),still=img.src
 const label=button.querySelector('span')
 img.loading='eager'
 let playing=false
 function play(on){
  playing=on
  img.src=on?button.dataset.gif:still
  label.textContent=on?(cn?'停止动图':'Stop animation'):(cn?'播放动图':'Play animation')
 }
 img.onerror=()=>{if(playing)play(false)}
 button.onclick=()=>play(!playing)
 modal.showModal()
 modal.scrollTop=0
 animate(false)
 if(!reduced.matches)play(true)
 history.replaceState(null,'',hash)
}
async function close(){
 if(closing||!modal.open)return
 closing=true
 modal.classList.add('leaving')
 await animate(true)
 modal.close()
 content.replaceChildren()
 modal.classList.remove('leaving')
 active.focus({preventScroll:true})
 history.replaceState(null,'',location.pathname+location.search)
 closing=false
}
modal.querySelector('.top button').onclick=close
modal.oncancel=e=>{e.preventDefault();close()}
modal.onclick=e=>{if(e.target===modal)close()}
const bar=document.querySelector('#filters')
const input=bar.querySelector('input'), swap=document.querySelector('#swap')
const more=bar.querySelector('#more'), panel=bar.querySelector('#tags')
const topics=[...bar.querySelectorAll('[data-group]')]
const facets=[...panel.querySelectorAll('[data-tag]')]
const clear=bar.querySelector('#clear')
const normalize=s=>s.normalize('NFKC').toLowerCase().replaceAll('粘','黏')
const cases=[...document.querySelectorAll('.gallery > details')].map(el=>({
 el,tags:new Set(el.dataset.tags.split(' ')),terms:normalize(el.dataset.terms)
}))
const params=new URLSearchParams(location.search)
let group=topics.find(b=>b.dataset.group===params.get('field'))?.dataset.group||'all'
const selected=new Set((params.get('tags')||'').split(',').filter(id=>facets.some(b=>b.dataset.tag===id)))
input.value=params.get('q')||''
function expand(on){
 panel.hidden=!on
 more.setAttribute('aria-expanded',String(on))
 more.querySelector('span').textContent=on?'−':'+'
}
function filter(){
 const words=normalize(input.value.trim()).split(/\s+/)
 let n=0
 for(const {el,tags,terms} of cases){
  const show=(group==='all'||tags.has(group))&&[...selected].every(t=>tags.has(t))&&words.every(w=>terms.includes(w))
  el.hidden=!show
  if(show)n++
 }
 topics.forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.group===group)))
 facets.forEach(b=>b.setAttribute('aria-pressed',String(selected.has(b.dataset.tag))))
 bar.querySelector('output').textContent=cn?n+' 个案例':n+(n===1?' case':' cases')
 bar.querySelector('#empty').hidden=n!==0
 clear.hidden=group==='all'&&!selected.size&&!input.value
 for(const [k,v] of Object.entries({field:group==='all'?'':group,tags:[...selected].join(','),q:input.value.trim()})){
  if(v)params.set(k,v);else params.delete(k)
 }
 const query=params.size?'?'+params:''
 swap.search=query
 history.replaceState(null,'',location.pathname+query+location.hash)
}
topics.forEach(b=>b.onclick=()=>{group=b.dataset.group;filter()})
facets.forEach(b=>b.onclick=()=>{
 const id=b.dataset.tag
 if(selected.has(id))selected.delete(id);else selected.add(id)
 filter()
})
input.oninput=filter
more.onclick=()=>expand(panel.hidden)
function reset(){
 group='all';selected.clear();input.value='';filter()
}
clear.onclick=reset
expand(selected.size>0)
filter()
bar.hidden=false
function restore(){
 const d=document.getElementById(location.hash.slice(1))
 if(d?.matches('.gallery > details')){if(d.hidden)reset();show(d)}
 else if(modal.open)close()
}
if(modal.showModal){
 for(const d of document.querySelectorAll('.gallery > details')){
  const trigger=d.querySelector('summary')
  trigger.setAttribute('aria-haspopup','dialog')
  trigger.onclick=e=>{e.preventDefault();show(d)}
 }
 addEventListener('hashchange',restore)
 restore()
}
