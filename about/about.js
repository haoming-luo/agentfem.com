const button=document.getElementById('copy');
const status=button.querySelector('span');
const initial=status.textContent;
const summary=document.getElementById('summary');
let reset;
button.hidden=false;
button.addEventListener('click',async()=>{
  clearTimeout(reset);
  try{
    await navigator.clipboard.writeText(summary.textContent);
    status.textContent=button.dataset.ok;
  }catch{
    const range=document.createRange(),selection=getSelection();
    range.selectNodeContents(summary);
    selection.removeAllRanges();
    selection.addRange(range);
    status.textContent=button.dataset.fail;
  }
  reset=setTimeout(()=>status.textContent=initial,3000);
});
const language=document.getElementById('lang');
const other=language.getAttribute('href');
function keepAnchor(){
  const section=['#haoming-luo','#origins','#physical-ai'].includes(location.hash);
  language.href=other+(section?location.hash:'');
}
keepAnchor();
addEventListener('hashchange',keepAnchor);
