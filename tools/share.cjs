// Optional export: run with @napi-rs/canvas and the brand fonts on macOS.
// Use the same delta-coded FE snapshot and mesh symmetry as wave.js.
const {createCanvas}=require('@napi-rs/canvas');
const fs=require('node:fs');
const {join}=require('node:path');
const site=path=>join(__dirname,'..',path);
const html=fs.readFileSync(site('index.html'),'utf8');
const bytes=Buffer.from(html.match(/data-preview="([^"]+)"/)[1],'base64');
const data=new Int16Array(bytes.buffer,bytes.byteOffset,bytes.length/2);
if(data.length!==26*241) throw Error('Unexpected wave frame');
for(let i=0;i<data.length;i++)if(i%241)data[i]+=data[i-1];
const canvas=createCanvas(1200,630),g=canvas.getContext('2d');
const bg=g.createRadialGradient(850,350,20,850,350,850);
bg.addColorStop(0,'#143061');bg.addColorStop(.57,'#091729');bg.addColorStop(1,'#040810');
g.fillStyle=bg;g.fillRect(0,0,1200,630);
let prev;
for(let j=-24;j<=24;j++){
 const edge=Math.min(1,(24-Math.abs(j))/14);
 const fade=edge*edge*(3-2*edge);
 const row=Array.from({length:241},(_,i)=>{
  const s=data[(25-Math.abs(j))*241+i]*Math.sign(j)/1550;
  return [895+(i-80)*9+j*4,340-(i-80)*3+j*5.3-s*174,s];
 });
 if(prev)for(let i=0;i<240;i++){
  const a=row[i],b=row[i+1],c=prev[i+1],d=prev[i];
  if(a[0]>1205)break;
  const h=(a[2]+b[2]+c[2]+d[2])/4;
  const t=Math.min(1,Math.abs(h)*1.48),v=Math.round(80+155*t);
  const color=h>0?'rgb('+Math.round(25+53*t)+','+v+',255)':'rgb('+Math.round(54+201*t)+',130,'+Math.round(255-150*t)+')';
  g.beginPath();g.moveTo(a[0],a[1]);for(const p of [b,c,d])g.lineTo(p[0],p[1]);g.closePath();
  g.globalAlpha=.95*fade;g.fillStyle='#071631';g.fill();
  g.globalAlpha=fade*(.055+.76*t*t);g.fillStyle=color;g.fill();
  g.globalAlpha=fade*(.38+.56*t);g.strokeStyle=t>.8?'#e8ffff':color;
  g.lineWidth=.66+t*.52;g.stroke();
 }
 prev=row;
}
g.globalAlpha=1;
const veil=g.createLinearGradient(350,0,805,0);
veil.addColorStop(0,'#060c17');veil.addColorStop(1,'rgba(6,12,23,0)');
g.fillStyle=veil;g.fillRect(0,0,1200,630);
g.fillStyle='#f6f9ff';
g.font='bold 42px "Helvetica Neue"';g.letterSpacing='-1.15px';
g.fillText('AgentFEM',77,111);
const background=g.getImageData(0,0,1200,630);
for(const zh of [false,true]){
 g.putImageData(background,0,0);
 g.save();
 g.font=zh?'bold 85px "Helvetica Neue","Hiragino Sans GB"':'bold 78px "Helvetica Neue"';
 g.letterSpacing=zh?'-2px':'-1.6px';
 g.fillText(zh?'AI 原生':'AI-Native',74,312);
 g.fillText(zh?'有限元仿真':'Simulation',74,407);
 g.font='30px "Helvetica Neue","Hiragino Sans GB"';
 g.fillStyle='#b9cbe1';g.letterSpacing='-.3px';
 g.fillText(zh?'道生一，一生万象。':'Free and open-source FEA.',78,502);
 fs.writeFileSync(site(zh?'share-zh.jpg':'share-en.jpg'),canvas.toBuffer('image/jpeg',94));
 g.restore();
}
