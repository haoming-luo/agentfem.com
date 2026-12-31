import {readFileSync} from 'node:fs';

// Use the localized homepage as the single source for navigation and footer.
export function navigation(zh,section){
 const home=readFileSync(new URL(zh?'../zh/index.html':'../index.html',import.meta.url),'utf8');
 const prefix=zh?'/zh':'',current='href="'+prefix+'/'+section+'/"';
 const fragment=tag=>home.match(new RegExp('<'+tag+'>[\\s\\S]*?</'+tag+'>'))[0]
  .replaceAll('href="#home"','href="'+prefix+'/"')
  .replaceAll('href="#','href="'+prefix+'/#');
 const bar=fragment('header');
 if(!bar.includes(current))throw Error('Missing navigation entry: '+section);
 return {
  header:other=>bar.replace(current,'aria-current="page" '+current)
   .replace(/id="lang" href="[^"]+"/,'id="lang" href="'+other+'"'),
  footer:fragment('footer')
 };
}
