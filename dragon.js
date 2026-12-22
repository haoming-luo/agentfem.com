// Original Crew Dragon re-entry study. 600 × 420, transparent; caller owns scale/time.
// Layout: NASA Commercial Crew Press Kit, p.20. Illustrative surface mesh and
// bow-shock lines, not computed temperatures, flight geometry or telemetry.
export function dragon(ctx,t=0){
 const PI=Math.PI,TAU=PI*2,C=Math.cos,S=Math.sin;
 t=Number.isFinite(t)?t-Math.floor(t):0;
 const cycle=t*TAU, breathe=.5+.5*C(cycle);
 let g=ctx;
 const stops=(gr,colors)=>{
  colors.forEach((c,i)=>gr.addColorStop(i/(colors.length-1),c));return gr;
 };
 const lin=(x,y,X,Y,...colors)=>stops(g.createLinearGradient(x,y,X,Y),colors);
 function paint(p,fill,line,b=.8){
  if(fill){g.fillStyle=fill;g.fill(p)}
  if(line){g.lineWidth=b;g.strokeStyle=line;g.stroke(p)}
 }
 function line(points,c,b){
  const p=new Path2D();for(const q of points)p.lineTo(...q);paint(p,null,c,b);
 }
 function oval(x,y,r,h,fill,stroke,b){
  const p=new Path2D();p.ellipse(x,y,r,h,0,0,TAU);paint(p,fill,stroke,b);return p;
 }
 function halo(x,y,r,h,color){
  g.save();g.translate(x,y);g.scale(r,h);
  const q=stops(g.createRadialGradient(0,0,0,0,0,1),[color+'bc',color+'53',color+'13',color+'00']);
  g.fillStyle=q;g.fillRect(-1,-1,2,2);g.restore();
 }
 const white='#f1fdff',navy='#04172c';
 function blank(){
  const p=new Path2D();
  p.moveTo(-146,105);p.bezierCurveTo(-148,67,-124,1,-92,-84);
  p.bezierCurveTo(-81,-116,-76,-157,-26,-164);
  p.bezierCurveTo(-11,-167,11,-167,26,-164);
  p.bezierCurveTo(76,-157,81,-116,92,-84);
  p.bezierCurveTo(124,1,148,67,146,105);
  p.ellipse(0,105,146,41,0,0,PI);
  p.closePath();return p;
 }
 const profile=[[-166,0],[-164,26],[-161,39],[-156,50],[-149,59],[-141,66],[-132,72],[-117,80],[-94,88.5],[-60,101],[-20,115],[20,128.5],[57,139.5],[80,144.5],[105,146]];
 function radius(y){
  let j=1;
  while(j<profile.length-1&&profile[j][0]<y)j++;
  const [a,b]=profile[j-1],[c,d]=profile[j];
  return b+(d-b)*(y-a)/(c-a);
 }
 function at(u,y){const r=radius(y);return [r*S(u),y-r*.28*C(u)]}
 const seq=(n,fn)=>Array.from({length:n},(_,i)=>fn(i/(n-1),i));
 function parallel(y,u=-PI/2,v=PI/2){return seq(61,k=>at(u+(v-u)*k,y))}
 function meridian(u,a,b){return seq(45,k=>at(u,a+(b-a)*k))}
 function band(a,b,c){
  const p=new Path2D();
  for(const v of [...parallel(a),...parallel(b).reverse()])p.lineTo(...v);
  p.closePath();paint(p,c);
 }
 // A local tangent frame for the hatch, pressure windows and thruster recesses.
 function tangent(u,y,fn){
  g.save();g.translate(...at(u,y));
  g.transform(C(u),.28*S(u),.315*S(u),1-.088*C(u),0,0);
  fn();g.restore();
 }
 function rect(x,y,w,h,r,c,s,b){
  const path=new Path2D();path.roundRect(x,y,w,h,r);paint(path,c,s,b);return path;
 }
 function lens(x,y,w,h){
  oval(x,y,w+2.8,h+2.8,'#28496a',white,1);
  oval(x,y,w+1,h+1,lin(x-w,y-h,x+w,y+h,'#d7f8ff','#285480','#04162f','#4eaccd'));
  oval(x,y,w-1,h-1,lin(x,y-h,x,y+h,'#082542','#020a18','#081a34','#186691'),'#01101e',1.3);
  const r=new Path2D();r.ellipse(x,y,w-2,h-2,0,3.35,4.87);
  paint(r,null,'#b3f7ff',1.45);
  oval(x-w*.36,y-h*.5,w*.33,h*.105,'#8be4ff7c');
  oval(x+w*.3,y+h*.64,w*.36,h*.065,'#ff9c555e');
 }
 function rivet(x,y,r=.83){
  oval(x,y,r,r,'#153352','#deeffd88',.4);
  oval(x-.15,y-.26,r*.35,r*.3,white);
 }
 function hatch(){
  const panel=lin(-36,-33,28,32,'#f6ffff','#aed4e6','#6690b4','#3a6388');
  rect(-37,-36,74,77,15,'#274366','#c9f4ff',1.2);
  rect(-35,-34,70,73,13,panel,'#06172d',1.4);
  rect(-31,-29.5,62,65,10,null,'#153655',.85);
  rect(-30,-28,60,62,9,null,'#defaff88',.7);
  for(let i=-2;i<=2;i++){
   rivet(i*10,-32.2);rivet(i*10,37);
   rivet(-33,2+i*10);rivet(33,2+i*10);
  }
  for(const s of [-1,1]){
   rect(-39,s*20-4,9,9,2,navy,white,.6);
   rect(-38,s*20-3,6,7,1,lin(-38,0,-32,0,'#6b91aa','#ecffff','#587494'));
  }
  rect(19,-3,6,15,2,'#244661','#c0e7fa',1);
  rect(20.5,-1,3,9,1,'#e59b63');
  lens(-2,-6,10,10);
  for(let j=-1;j<=1;j++)rect(-2+j*6,24,3,1,0,'#345976');
 }
 function pod(u){
  tangent(u,34,()=>{
   const p=new Path2D('M-26 48 Q-33 38 -28 7 L-17 -40 Q-13 -52 0 -57 Q13 -53 17 -37 L28 4 Q34 38 26 48 Q0 56 -26 48Z');
   paint(p,lin(-28,5,28,0,'#36516e','#152c42','#061321','#172d43','#648eac'),'#adcddd',1.2);
   for(const s of [-1,1]){
    oval(s*12,18,10.6,18,'#183045','#8aa2aa',1);
    oval(s*12,18,9,16,lin(0,2,0,34,'#030913','#071b2e','#81432d'),'#020913',1.6);
    oval(s*12,12,6,9,'#010710');
    oval(s*7,-20,4.1,6.6,'#010910','#4a6e84',1);
   }
   line([[-22,41],[0,44],[22,41]],'#cfecfb80',.8);
  });
 }
 function capsule(){
  g.save();
  const shell=blank();
  paint(shell,lin(-146,30,146,5,'#2da1cb','#a4dcf3','#d3eff9','#8bb6d8','#47789d','#173456','#031729','#0e486f'),'#a5f8ff',1.7);
  g.clip(shell);
  halo(-52,-108,99,162,'#f1ffff');
  halo(-86,24,27,164,'#d8faff');
  halo(76,-32,72,225,'#0a2043');
  g.fillStyle=lin(0,4,0,98,'#ff872100','#fc814200','#ff9055bc','#ffd98d');g.fillRect(-150,4,300,100);
  // Fine, conformal latitude/longitude lines. Seams are separate.
  for(let j=0;j<57;j++){
   const u=PI*(j/56-.5);
   line(meridian(u,-158,103),j%4===0?'#082f5566':'#13567d42',.51);
   line(meridian(u+.003,-157,103),'#77eeff7a',.38);
  }
  for(let y=-153;y<103;y+=7.6)line(parallel(y),'#8efbff91',.48);
  for(const y of [-118,-111,-78,12,70,84,94,99]){
   line(parallel(y),'#00132999',y===-118?3:1);
   line(parallel(y+1.2),'#e4ffffba',.85);
  }
  // Nose cone, its circumferential split and the flush hinge.
  const cap=new Path2D();
  cap.moveTo(-94,-175);cap.lineTo(94,-175);
  for(const p of parallel(-118).reverse())cap.lineTo(...p);
  cap.closePath();
  paint(cap,lin(-84,-134,75,-154,'#65ccf2','#eefbff','#a4d9ef','#5887b1','#103960','#206e9a'));
  line(parallel(-119.7),'#98f3ff',1.05);
  for(const u of [-1.13,-.54,.5,1])line(meridian(u,-157,-119),'#30567573',.55);
  tangent(.42,-115,()=>{rect(-12,-5,24,11,3,navy,white,.8);rect(-9,-3,18,6,1,'#587fa2');line([[-7,0],[7,0]],'#b3eaff',1)});
  for(const u of [-1.39,-.98,-.78,-.46,.21,.67,1.03,1.35]){
   line(meridian(u,-109,85),'#092949a8',.9);
   line(meridian(u+.01,-109,84),'#c1f9ff8f',.55);
  }
  for(const y of [-105,76])for(let i=-18;i<=18;i++)rivet(...at(i*.081,y),.63);
  for(const u of [-1.17,.90])pod(u);
  for(const u of [-.73,.48]){
   tangent(u,-61,()=>{
    rect(-18,-21,36,42,14,lin(-17,-10,17,7,'#6488a2','#e9fcff','#49779a'),'#112b43',.92);
    lens(0,0,13.4,16.5);
   });
  }
  tangent(-.116,-13,hatch);
  tangent(-.109,53,()=>{
   rect(-16,-4,32,9,3,'#678da2',navy,.7);
   for(let j=0;j<7;j++)rect(j*4-13,-2,2,5,1,navy);
  });
  for(const u of [-.83,-.60,.37,.56,1.37]){
   tangent(u,46,()=>{
    rect(-5,-6,10,12,3,'#35516a','#aaddfa',.7);
    oval(0,0,3,3,navy,'#b8ddf2',.6);
   });
  }
  band(85,99,lin(-145,0,146,0,'#ffab60','#9b6954','#443438','#0a1930','#441923','#e8612a'));
  for(let i=-22;i<=22;i++){
   line(meridian(i*.069,86,98),'#101019aa',.7);
   rivet(...at(i*.069+.023,92),.85);
  }
  g.restore();
  // Subtle edge reflection on the shaded side.
  line([[92,-84],...meridian(1.565,-84,96)],'#57caff',1.35);
  const shield=oval(0,105,146,42,lin(0,63,0,147,'#ffbd6e','#cc4d19','#662321','#953016','#ff6922','#fff5cf'),'#ffe0a4',1.7);
  g.save();g.clip(shield);
  halo(-27,124,173,42,'#ff7624');
  halo(-69,91,97,17,'#2f1123');
  for(let j=-21;j<=21;j++){
   const u=j*6.75;
   line([[u-7,62],[u+10,153]],'#42101968',.57);
  }
  for(let i=0;i<15;i++){
   const r=142-i*7.8;
   oval(1,103,r,39-i*2.2,null,i<4?'#ffda8fb0':'#ff984966',i<2?1.3:.82);
  }
  g.restore();
  for(const [r,h,l,c] of [[147,43,10,'#ff541f55'],[146,42,4.3,'#ffb14d'],[146,42,1.95,'#fffbdc']]){
   const p=new Path2D();p.ellipse(0,105,r,h,0,-.09,PI+.09);paint(p,null,c,l);
  }
 }
 // Streamline envelopes and short travelling glints share the same paths.
 function stream(side,i){
  const p=new Path2D(),z=i*.85+i*i*.064;
  p.moveTo(side*.1,151+z);
  p.bezierCurveTo(side*(94+z),151+z,side*(138+.52*z),135+z,side*(153+z),103+.15*z);
  p.bezierCurveTo(side*(170+z),64,side*(165+z*1.32),-60,side*(172+z*2.8+27*S(i*9)),-445);
  return p;
 }
 function draw(moving){
  g.save();g.translate(281,196);g.rotate(.917);g.lineCap='round';g.lineJoin='round';
  if(!moving){
   halo(7,86,254,119,'#852b17');
   halo(-22,138,192,61,'#ff650c');
  }
  for(const sign of [-1,1]){
   if(!moving){
    halo(sign*148,89,56,114,'#ff5f0c');
    halo(sign*159,-28,46,206,'#8b421f');
   }
   const plasma=lin(0,165,0,-310,'#ffda85','#ff9b46','#eb552a','#a35544aa','#4d789f6b','#378aff00');
   const spec=lin(0,148,0,-252,'#fff6cf','#ffc389','#ff7538','#86bfff66','#89d6ff00');
   for(let i=0;i<29;i+=moving?2:1){
    const p=stream(sign,i),f=(1-i/29)**2;
    g.globalAlpha=(i%3===0?.69:.28)*f+.035;
    if(!moving)paint(p,null,plasma,i<7?1.1:.62);
    else{
     g.setLineDash([8+i*.6,189-i*.6]);g.lineDashOffset=-197*(t*((i%3)+1)+i*.796);
     g.globalAlpha=.72*f+.11;paint(p,null,spec,i<6?1.45:.9);g.setLineDash([]);
    }
   }
   g.globalAlpha=1;
  }
  if(!moving){capsule();g.restore();return}
  g.save();g.globalCompositeOperation='lighter';g.globalAlpha=.45+.18*breathe;
  halo(-54,144,87,16,'#ff7329');halo(124,124,39,10,'#ff4b13');
  halo(-141,107,22,35,'#ff9325');halo(143,96,21,43,'#ff6823');
  g.restore();g.restore();
 }
 // Cache the detailed body at the requested scale. Fade only our private
 // working layer; never mask or clear the calling page's content.
 const mat=ctx.getTransform(),s=Math.min(3,Math.max(1,Math.ceil(Math.hypot(mat.a,mat.b)*2)/2));
 const cache=dragon.layers||(dragon.layers=new WeakMap());
 let layer=cache.get(ctx);
 if(!layer||layer.s!==s){
  const surface=()=>{
   const c=typeof OffscreenCanvas==='function'?new OffscreenCanvas(600*s,420*s):document.createElement('canvas');
   c.width=600*s;c.height=420*s;
   const pen=c.getContext('2d');pen.scale(s,s);return pen;
  };
  layer={s,base:surface(),motion:surface()};cache.set(ctx,layer);
  g=layer.base;draw(false);
  {
   g=layer.motion;
   const edge=(x,y)=>{
    const q=g.createLinearGradient(0,0,x,y);
    for(const [k,c] of [[0,'#0000'],[.04,'#0005'],[.10,'#000'],[.91,'#000'],[.97,'#0004'],[1,'#0000']])q.addColorStop(k,c);
    return q;
   };
   layer.edges=[edge(600,0),edge(0,420)];
  }
 }
 g=layer.motion;
 g.clearRect(0,0,600,420);g.drawImage(layer.base.canvas,0,0,600,420);draw(true);
 g.save();g.globalCompositeOperation='destination-in';
 for(const fade of layer.edges){g.fillStyle=fade;g.fillRect(0,0,600,420)}
 g.restore();ctx.drawImage(g.canvas,0,0,600,420);
}
