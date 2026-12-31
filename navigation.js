const $=id=>document.getElementById(id);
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
hamburger.onclick=()=>menu(!links.classList.contains('open'));
document.addEventListener('click',e=>{if(!hamburger.contains(e.target))menu(false)});
document.addEventListener('keydown',e=>{
 if(e.key==='Escape'&&links.classList.contains('open')){menu(false);hamburger.focus({preventScroll:true})}
});
document.addEventListener('focusin',e=>{if(!links.contains(e.target)&&e.target!==hamburger)menu(false)});
