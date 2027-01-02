const links=document.getElementById('links'),hamburger=document.getElementById('hamburger');
const tools=hamburger.parentNode, product=links.querySelector('.product');
const label=product?.querySelector('summary');
const narrow=matchMedia('(max-width:930px)');
function menu(open){
 if(!open&&product)product.open=false;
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
 if(inLinks)(narrow.matches?hamburger:label||links.firstElementChild).focus({preventScroll:true});
}
narrow.addEventListener('change',navLayout);
navLayout();
hamburger.onclick=()=>menu(!links.classList.contains('open'));
document.addEventListener('click',e=>{
 if(!hamburger.contains(e.target)&&!label?.contains(e.target))menu(false);
});
document.addEventListener('keydown',e=>{
 if(e.key!=='Escape')return;
 if(product?.open){product.open=false;label.focus({preventScroll:true})}
 else if(links.classList.contains('open')){menu(false);hamburger.focus({preventScroll:true})}
});
document.addEventListener('focusin',e=>{
 if(!links.contains(e.target)&&e.target!==hamburger)menu(false);
 // On touch layouts, closing on focus would move the tapped link before click.
 else if(!narrow.matches&&product?.open&&!product.contains(e.target))product.open=false;
});
