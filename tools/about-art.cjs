// The project emblem is a mathematical illustration, not solver output.
// Optional offline renderer. No runtime package or network requests.
const {createCanvas} = require('@napi-rs/canvas');
const fs = require('node:fs'), path = require('node:path');
const {cos,sin,PI,atan2,hypot} = Math;
const N=432, M=36, tau=2*PI;
const ribbon=createCanvas(2016,1680), ctx=ribbon.getContext('2d');
ctx.scale(2.8,2.8); ctx.lineCap='round'; ctx.lineJoin='round';
function point(t,v){
  const x=sin(t)+2*sin(2*t), y=cos(t)-2*cos(2*t), z=-sin(3*t);
  const az=atan2(-sin(t)+4*sin(2*t),cos(t)+4*cos(2*t));
  const twist=2*t+.58*cos(3*t);
  const w=.59*cos(v)*cos(twist)-.29*sin(v)*sin(twist);
  const a=x-sin(az)*w, b=y+cos(az)*w, c=z+.59*cos(v)*sin(twist)+.29*sin(v)*cos(twist);
  const ang=-.40, pitch=.32;
  return [325+98*(a*cos(ang)-b*sin(ang)),310+86*((b*cos(ang)+a*sin(ang))*cos(pitch)+c*sin(pitch)),
    c*cos(pitch)-(b*cos(ang)+a*sin(ang))*sin(pitch)];
}
const pts=Array.from({length:N+1},(_,i)=>Array.from({length:M+1},(_,j)=>point(tau*i/N,tau*j/M)));
const cells=[];
for(let i=0;i<N;i++)for(let j=0;j<M;j++){
  const a=pts[i][j],b=pts[i+1][j],c=pts[i+1][j+1],d=pts[i][j+1];
  const u=b.map((x,k)=>x-a[k]),v=d.map((x,k)=>x-a[k]);
  const x=u[1]*v[2]-u[2]*v[1],y=u[2]*v[0]-u[0]*v[2],z=u[0]*v[1]-v[0]*u[1];
  const mag=hypot(x,y,z)||1;
  cells.push({i,j,a,b,c,d,depth:(a[2]+c[2])/2,nz:Math.abs(z/mag),light:Math.abs((x*.28-y*.66+z*.69)/mag)});
}
const mix=(a,b,t)=>a.map((x,k)=>x+(b[k]-x)*t);
const rgb=(c,a)=>'rgba('+c.map(x=>Math.min(255,Math.max(0,Math.round(x)))).join(',')+','+Math.min(1,a)+')';
for(const {i,j,a,b,c,d,depth,nz,light} of cells.sort((a,b)=>a.depth-b.depth)){
  const t=tau*i/N;
  const rim=(1-nz)**2, shine=light**5, front=.76+.26*Math.tanh(depth+.24);
  const hue=.5+.5*cos(t*3+.6),heat=Math.max(0,cos(t-.06))**10;
  const ink=mix(mix([73,98,243],[67,231,255],hue),[255,146,82],heat);
  const color=mix(ink,[248,252,255],.68*shine+.26*rim);
  const s=.04+front*(.21+1.82*shine+.80*rim+.28*heat);
  ctx.beginPath();ctx.moveTo(a[0],a[1]);for(const p of [b,c,d])ctx.lineTo(p[0],p[1]);ctx.closePath();
  ctx.fillStyle=rgb(mix([5,12,35],color,.015+s*.51),.85);ctx.fill();
  ctx.lineWidth=.76+.42*s;ctx.strokeStyle=rgb(color,.39+s*.76);
  ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();
  if(i%2===0){
    ctx.lineWidth=.63;ctx.strokeStyle=rgb(color,.25+s*.62);
    ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(d[0],d[1]);ctx.stroke();
    ctx.fillStyle=rgb(mix(color,[255,255,255],.55),.24+s*.8);
    ctx.beginPath();ctx.arc(a[0],a[1],.62+.5*s,0,tau);ctx.fill();
  }
}
// Soft light from the fine grid against the dark background.
const glow=createCanvas(ribbon.width,ribbon.height),g=glow.getContext('2d');
g.filter='blur(11px)';g.drawImage(ribbon,0,0);
ctx.setTransform(1,0,0,1,0,0);
ctx.globalCompositeOperation='lighter';ctx.globalAlpha=.50;ctx.drawImage(glow,0,0);
const dir=path.join(__dirname,'../about');
fs.mkdirSync(dir,{recursive:true});
fs.writeFileSync(path.join(dir,'knot.webp'),ribbon.toBuffer('image/webp',94));
const small=createCanvas(1008,840),mobile=small.getContext('2d');
mobile.imageSmoothingQuality='high';
mobile.drawImage(ribbon,0,0,1008,840);
fs.writeFileSync(path.join(dir,'knot-1008.webp'),small.toBuffer('image/webp',93));
if(process.argv[2]){
  const proof=createCanvas(720,600),p=proof.getContext('2d');
  p.fillStyle='#061021';p.fillRect(0,0,720,600);p.drawImage(ribbon,0,0,720,600);
  fs.writeFileSync(process.argv[2],proof.toBuffer('image/png'));
}
