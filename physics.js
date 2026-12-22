// Interactive engineering illustrations. Geometry and motion are illustrative,
// not solver predictions or finite element models of the named landmarks.
export function landmark(canvas,kind,t,dragon){
 const g=canvas.getContext('2d'),w=canvas.clientWidth,h=canvas.clientHeight;
 if(!g||!w||!h)return;
 // Oversample the thin ligaments, but cap the long edge on very wide screens.
 const d=kind===7?Math.min(3.5,1320/Math.max(w,h)):Math.min(2.5,devicePixelRatio||1);
 const W=Math.round(w*d),H=Math.round(h*d);
 if(canvas.width!==W||canvas.height!==H){canvas.width=W;canvas.height=H}
 const s=Math.min(W/600,H/420);
 g.save();g.setTransform(s,0,0,s,W/2-300*s,H/2-210*s);
 g.clearRect(-400,-400,1400,1220);
 g.lineCap=g.lineJoin='round';
 const tau=2*Math.PI,phase=tau*t,{sin,cos,pow}=Math;
 const pale='#d5f7ff',ice='#78e5ff',blue='#2984f9',gold='#ffb172';
 function grad(x,y,u,v,...stops){
  const c=g.createLinearGradient(x,y,u,v);stops.forEach((a,i)=>c.addColorStop(i/(stops.length-1),a));return c;
 }
 function path(pts,c,l=1,f){
  g.beginPath();for(const p of pts)g.lineTo(...p);
  if(f){g.closePath();g.fillStyle=f;g.fill()}
  if(c){g.strokeStyle=c;g.lineWidth=l;g.stroke()}
 }
 function line(a,b,c,l){path([a,b],c,l)}
 function glow(x,y,r,c){
  const b=g.createRadialGradient(x,y,0,x,y,r);b.addColorStop(0,c);b.addColorStop(1,'transparent');
  g.fillStyle=b;g.fillRect(x-r,y-r,r*2,r*2)
 }
 const mix=(a,b,k)=>a.map((x,i)=>x+(b[i]-x)*k);
 const series=(n,f)=>Array.from({length:n+1},(_,i)=>f(i/n,i));
 function eiffel(){
  g.translate(300,373);g.scale(1.13,1);
  const P=(x,y,z)=>{
   const depth=z,k=1.21/(1-depth/760+y*.00054);
   return [x*k,-y*k+depth*.19*k]
  };
  const radius=[[0,62.5,13],[14,54,13],[32,45,12],[57,35.3,11.2],[80,28,9],[115,20,7.3],[135,15.4,6],[165,12.6,4.4],[205,9.2,3.1],[252,6.4,2.2],[276,5.2,1.5]];
  function rail(y){
   const j=radius.findIndex(a=>a[0]>=y),a=radius[Math.max(j-1,0)],b=radius[j];
   return mix(a,b,(y-a[0])/(b[0]-a[0]||1));
  }
  const signs=[-1,1],sides=[[-1,-1],[1,-1],[-1,1],[1,1]];
  const metal=grad(0,0,0,-320,'#f19059','#ffd499','#53d7ff','#539aff','#8ae7ff');
  glow(5,-146,210,'#075be740');
  for(const [a,b] of sides){
   const at=(y,u,v)=>{const [,r,m]=rail(y);return P(a*(r-u*m),y,b*(r-v*m))};
   const base=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([i,j])=>P(a*56+9*i,0,b*56+9*j));
   path(base,ice,.8,'#243962');path(base.map(([x,y])=>[x,y+4]),blue,1.4);
   const levels=[0,9,18,27,36,45,54,58,65,74,82,91,99,107,115,122,130,139,148,157,166,175,184,193,202,211,220,229,238,247,256,265,276];
   for(let j=1;j<levels.length;j++){
    const y=levels[j-1],z=levels[j];
    for(const [u,v] of [[1,0],[0,1],[0,0],[1,1]]){
     const A=at(y,u,v),B=at(z,u,v);
     line(A,B,b>0?metal:'#4279c9',y>140?1:1.9);
    }
    for(const [u,v] of [[1,0],[0,1]]){
     const A=at(y,0,0),B=at(z,0,0),C=at(z,u,v),D=at(y,u,v);
     path([A,B,C,D],b>0?metal:blue,.7,b>0?'#0b326451':'#11275655');
     line(A,C,b>0?metal:blue,1);line(B,D,b>0?metal:blue,.84);
     if(y<120)for(const k of [.2,.4,.6,.8])line(mix(A,B,k),mix(D,C,k),metal,.55);
    }
   }
   if(b===1)glow(...at(26,.5,.5),48,'#ff87483c');
  }
  for(const side of [0,1]){
   const face=(x,y)=>{const [,r]=rail(y);return side?P(r,y,x):P(x,y,r)};
   const arch=(k,o)=>face((45-o)*cos(k*Math.PI),11+(43-o)*sin(k*Math.PI));
   for(const o of [0,2.6,4.1])path(series(54,k=>arch(k,o)),o?gold:pale,o?1:1.6);
   for(let i=3;i<32;i++){
    const k=i/34;
    line(arch(k,0),arch(k+.029,4.1),gold,.82);
    line(arch(k,0),face(30*cos(k*Math.PI),54),metal,.72);
   }
   for(let y=123;y+7<=276;y+=7){
    const r=rail(y)[1],r1=rail(y+7)[1];
    for(const a of signs)line(face(-a*r,y),face(a*r1,y+7),ice,.9);
    line(face(-r,y),face(r,y),pale,.7);
   }
  }
  for(const [y,r,h] of [[55,38,6.4],[114,22,6],[119,20,2.6],[274,10,5],[282,9,2],[289,5,3]]){
   for(const edge of [-1,1]){
    const at=(v,u)=>edge<0?P(v,y+u,r):P(r,y+u,v);
    path([at(-r,0),at(r,0),at(r,h),at(-r,h)],ice,1.3,'#164077');
    for(let x=-r;x<r;x+=1.8)line(at(x,1),at(x,h-1),edge>0?ice:pale,.76);
    line(at(-r,h),at(r,h),pale,1.65);
   }
  }
  for(const i of signs)line(P(5*i,279,0),P(0,301,0),ice,2);
  line(P(0,287,0),P(0,330,0),pale,1.1);
  for(const y of [298,305,309,317])line(P(-2,y,0),P(2,y,0),ice,1.6);
  glow(...P(0,330,0),8,'#b2f5ffbe');
  // Fixed camera and base. Only the highlighted members change.
  const head=268-285*t;
  for(const side of signs){
   const member=(y,f)=>{const [,r,m]=rail(y);return P(side*(r-f*m),y,r)};
   for(let y=0;y<272;y+=4){
    const k=Math.exp(-(((y-head)/35)**2))*sin(phase/2);
    if(k<.015)continue;
    g.globalAlpha=k;
    for(const f of [0,1])line(member(y,f),member(y+4,f),'#fff9cf',2.7);
    if(y%12===0)glow(...member(y,.5),23,'#ffb26391');
   }
  }
  g.globalAlpha=1;
 }
 function clifton(){
  const swing=sin(2*phase)*11;
  const P=(x,y,z)=>{
   const k=1/(1+x/850-z/900);
   return [351+(.988*x+.85*z)*k,225+(-y-.32*x+.39*z)*k];
  };
  const bend=x=>Math.abs(x)>165?0:cos(x*Math.PI/330);
  const top=(x,r=swing)=>bend(x)*(4+r);
  glow(315,210,239,'#004bcb49');
  // Gorge contour lines recede below the span.
  for(const side of [-1,1])for(let i=0;i<31;i++){
   const linework=series(38,u=>{
    const z=u*180-90;return P(side*(182-i*.94+6*cos(z/13+i*.11)+3*sin(z*.27)), -8-i*3.7+5*cos(z/18),z)
   });
   path(linework,'rgba(64,154,255,'+(.34*(1-i/31))+')',.9);
  }
  const signs=[-1,1];
  function tower(x){
   for(const [y,h,l,w] of [[-58,46,16,22],[-12,13,12,19],[64,3,7,16],[68,2,6,15]]){
    for(const z of [w,-w]){
     const side=z===w;
     const a=side?P(x-l,y,w):P(x-l,y,-w),b=side?P(x+l,y,w):P(x-l,y,w);
     const c=side?P(x+l,y+h,w):P(x-l,y+h,w),e=side?P(x-l,y+h,w):P(x-l,y+h,-w);
     path([a,b,c,e],blue,.95,side?'#124075':'#0b234b');
     for(let i=0;i<h;i+=3)line(mix(a,e,i/h),mix(b,c,i/h),blue,.65);
    }
   }
   for(const sign of signs){
    const post=(y,u,v)=>P(x+u*(8.8-.05*y),y,sign*12+v*(5-.021*y));
    for(const [u,v] of [[-1,1],[-1,-1]]){
     const p=(y,j)=>v===1?post(y,j,1):post(y,-1,j);
     path([p(0,-1),p(64,-1),p(64,1),p(0,1)],ice,1.3,v===1?'#165bad':'#112e63');
     for(let y=0;y<64;y+=2.3)line(p(y,-1),p(y,1),v===1?ice:blue,.76);
     for(const j of [-.55,0,.55])line(p(0,j),p(64,j),blue,.7);
    }
   }
   for(let h=48;h<65;h+=2){
    const a=P(x-6,h,-11),b=P(x-6,h,11);line(a,b,h===48?pale:blue,2);
   }
   for(const h of [65,68,70])line(P(x-7,h,-16),P(x-7,h,16),ice,1.7);
  }
  // Both anchorages meet the end of the main chains behind the towers.
  for(const sign of signs){
   const xa=216*sign,xb=232*sign;
   for(const z of [-12,12]){
    const a=P(xa,15.4,z),b=P(xa,-17,z),c=P(xb,-17,z),e=P(xb,10,z);
    path([a,b,c,e],blue,.94,'#0e2e61');
    for(let i=0;i<10;i++)line(mix(a,b,i/10),mix(e,c,i/10),blue,.6);
    line(a,e,ice,1.5);
   }
   for(let i=0;i<=11;i++)line(P(xa,15.4,i*2-11),P(xb,10,i*2-11),ice,.77);
  }
  tower(165);
  const field=grad(65,0,500,0,'#3776ff','#66d7ff','#ffe7af','#ffaa66','#73ddff','#267cfa');
  const deck=(x,z,y=0)=>P(x,top(x)+y,z);
  for(const k of [-1,1])path(series(84,u=>P(u*330-165,top(u*330-165,k*15),11)), '#82cfff60',.94);
  for(let z=-10;z<=10;z+=1)path(series(80,u=>deck(432*u-216,z)),field,1.8);
  for(const z of [-11,11]){
   const cable=x=>Math.abs(x)>165?71-(Math.abs(x)-165)*1.09:15+56*(x/165)**2+swing*.45*bend(x);
   for(const dy of [0,-6,3])path(series(80,u=>deck(u*432-216,z,dy)),field,1.75);
   for(let i=0;i<80;i++){
    const x=i*5-200;
    line(deck(x,z),deck(x+5,z,-6),field,.93);
    line(deck(x,z,-6),deck(x+5,z),field,.93);
    line(deck(x,z,-6),deck(x,z,3),pale,.95);
   }
   for(let i=1;i<60;i++){
    const x=i*5.5-165;
    line(deck(x,z),P(x,cable(x),z),z<0?'#277fe2':ice,.95);
   }
   for(const h of [0,2,4]){
    path(series(156,u=>{const x=u*432-216;return P(x,cable(x)+h,z)}),z<0?blue:ice,1.35);
   }
   for(let i=-160;i<=160;i+=8)line(P(i,cable(i),z),P(i,cable(i)+4,z),pale,.8);
  }
  for(const x of [-165,165]){
   for(const z of [-17,17]){
    const lip=sign=>P(x+sign*12,1,z);
    path([lip(-1),lip(1),P(x+12,-13,z),P(x-12,-13,z)],blue,1,'#134077');
    line(lip(-1),lip(1),pale,1.2);
   }
   for(let y=0;y<12;y++)line(P(x-12,-y,-18),P(x-12,-y,18),blue,.8);
  }
  tower(-165);
  for(const x of [-165,165])glow(...P(x,71,11),18,'#a0efffa8');
 }
 function coolingTower(){
  // Wind-induced lobes, intentionally amplified. No measured wind speeds
  // or critical loads are implied by this qualitative shell illustration.
  const load=(1-cos(phase))*.5;
  const amp=load**2;
  const shell=(v,a)=>{
   const lobe=amp*Math.sin(Math.PI*v)**1.18;
   const r=102*Math.hypot(1,1.97*(v-.28))+lobe*24*cos(5*a+.62);
   return [307+r*sin(a)+load*11*(1-v),61+v*270+.19*r*cos(a)];
  };
  const points=(v,back=false)=>series(64,u=>shell(v,(u-.5)*Math.PI+(back?Math.PI:0)));
  glow(285,210,233,'#135bad50');
  const base=(x,y)=>[307+x*184,370+33*y];
  for(const q of [1,-1]){
   for(let j=0;j<28;j++){
    const a=Math.PI*(j/28-.5)+(q===1?Math.PI:0);
    for(const dir of [-1,1]){
     const b=a+dir*.066;
     line(shell(1,a),base(sin(b),cos(b)),q===1?'#234570':'#699abc',4.6);
     if(q<0)line(shell(1,a),base(sin(b),cos(b)),'#c2eaff',1.15)
    }
   }
  }
  const ellipse=(v,c,h)=>path([...points(v),...points(v,true)],c,h);
  for(const y of [0,6]){
   const a=series(112,u=>base(sin(tau*u),cos(tau*u)));
   path(a.map(p=>[p[0],p[1]+y]),y?'#406e94':'#aee3f7',y?3:2);
  }
  const coat=grad(124,0,490,0,'#538ac9','#27539a','#85d6ff','#cff6ff','#60acdc','#17488e','#0b254e','#386dae','#8fdaff');
  const a=points(0),b=points(0,true);
  path([...a,...b],ice,3,grad(0,37,0,86,'#689dcb','#193760','#07182e'));
  const left=series(36,u=>shell(u,-Math.PI/2)),right=series(36,u=>shell(u,Math.PI/2));
  path([...a,...right,...points(1).reverse(),...left.reverse()],ice,1.4,coat);
  g.save();g.clip();
  for(let j=0;j<48;j++){
   const angle=(j/48-.5)*Math.PI,side=k=>series(28,u=>shell(u,angle+k*Math.PI/48));
   const f=cos(5*angle+.63),shade=sin(5*angle+.63);
   const strip=grad(0,60,0,340,'#09203e00',shade>0?'rgba(3,20,64,'+(amp*shade*.87)+')':'rgba(231,253,255,'+(-amp*shade*.7)+')','#00267300');
   path([...side(0),...side(1).reverse()],null,0,strip);
   if(f<-.25)path([...side(0),...side(1).reverse()],null,0,grad(0,81,0,324,'#ff962000','rgba(255,125,43,'+(-amp*f*.89)+')','#ff962000'));
   path(side(0),j%4?'#1029485e':'#08306492',j%4?.85:1.4);
  }
  for(let j=0;j<=27;j++)path(points(j/27),j%3?'#0c356154':'#e8f9ff92',j%3?.88:1.4);
  g.restore();
  for(const v of [0,.011,.99,1])path(points(v),pale,2);
  ellipse(0,'#ceefff',2.8);
  for(let j=0;j<6;j++){
   const y=78+j*32;
   const breeze=series(52,u=>[15+190*u,y+9*sin(4*u-phase+j*.24)-21*u**3]);
   const tint=g.createLinearGradient(15,0,205,0);
   tint.addColorStop(0,'#82eaff00');tint.addColorStop(.5,'#6ad5ff80');tint.addColorStop(1,'#92dfff00');
   path(breeze,tint,1.7);
   const u=(t+j*.333)%1;
   g.globalAlpha=sin(Math.PI*u)**2;path(breeze.slice(Math.floor(43*u),Math.floor(43*u)+9),pale,2);g.globalAlpha=1;
  }
 }
 function chiral(){
  // 2 x 2 x 6 cells. A fixed lower platen, a travelling upper platen and
  // a continuous angle along the height; qualitative, not a solved mesh.
  const squeeze=.5-.5*cos(phase),height=295-46*squeeze,spin=.60*squeeze;
  const pitch=63,depth=.234,az=-.87;
  const point=(x,z,h)=>{
   const a=az+spin*h/6;
   return [300+pitch*(cos(a)*x-sin(a)*z),
    357-height*h/6+pitch*depth*(sin(a)*x+cos(a)*z)];
  };
  glow(300,211,211,'#2560ae3d');
  const face=(side,x,y,d=1)=>side?point(-d,x,y):point(x,d,y);
  function bar(p,q,c,w){
   line(p,q,'#041932',w+1.5);line(p,q,c,w);
   line([p[0]-.55,p[1]-.8],[q[0]-.55,q[1]-.8],'#e5faffb3',.95);
  }
  function platen(h,top){
   const ring=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([x,z])=>point(x*1.13,z*1.13,h));
   const drop=ring.map(([x,y])=>[x,y+9]);
   path(drop,blue,1,'#0a1e3c');
   for(const j of [2,3]){
    const k=(j+1)%4;
    path([ring[j],ring[k],drop[k],drop[j]],'#71bcdf',1,grad(228,0,388,0,'#204d7c','#85cae9','#183662'));
   }
   path(ring,pale,1.35,grad(222,0,384,0,'#1c466d','#89c1e4','#badff5','#4f88b6'));
   if(top){
    // Chamfer and a recessed witness line on the moving compression plate.
    const edge=ring.map(p=>mix(p,point(0,0,h),.072));
    path([...edge,edge[0]],'#e3f9ffcc',1.3);
    for(const v of [-1,1])for(const u of [-1,1]){
     const [x,y]=point(v*.81,u*.81,h);
     g.beginPath();g.ellipse(x,y,4.8,1.6,0,0,tau);g.fillStyle='#305983';g.fill();
    }
    const p=point(0,0,h),q=point(.93,.16,h);
    bar(p,q,gold,5);
    line(point(-1,1,h),point(1,1,h),gold,3);
   }
  }
  platen(-.025,false);
  // Recessed cross ties behind the two illuminated faces.
  for(let j=0;j<6;j++){
   const p=point(0,0,j+.5);
   for(const v of [-1,0,1]){
    line(p,point(v,1,j+.5),'#173657',2);
    line(p,point(-1,v,j+.5),'#173657',2);
   }
  }
  for(let row=0;row<6;row++){
   for(const side of [1,0]){
    const P=(x,y)=>face(side,x,y+row);
    const dark=side?'#226099':'#3a93c7',lit=side?'#72c8fa':'#cef7ff';
    const rimLight=grad(...P(-.5,1),...P(.3,0),lit,side?'#4790c2':'#93dafa',dark,'#194773',lit);
    const body=[P(-1,0),P(1,0),P(1,1),P(-1,1)];
    path(body,null,0,side?'#051a34ac':'#09264a98');
    for(const v of [-1,0,1])bar(P(v,0),P(v,1),dark,3.5);
    for(let col=-1;col<=0;col++){
     const X=col+.5,R=.352;
     const polar=a=>P(X+R*cos(a),.5+R*sin(a));
     const ring=series(52,u=>polar(u*tau));
     // Inset back lip and front bevel give the ring a visible wall thickness.
     const inset=series(52,u=>face(side,X+R*cos(u*tau),row+.5+R*sin(u*tau),.905));
     path(inset,side?'#194a7e':'#275f97',6.2);
     for(let i=0;i<4;i++){
      const a=Math.PI*.25+i*Math.PI*.5;
      const p=P(X+.5*Math.sign(cos(a)),.5+.5*Math.sign(sin(a)));
      bar(p,polar(a+1.05),i%2?lit:dark,3.6);
     }
     path(ring,'#031b36',7.5);
     path(ring,rimLight,5.7);
     path(series(23,u=>polar(.22+u*2.45)),side?'#a5dfff':pale,1.35);
     path(series(18,u=>polar(3.55+u*1.83)),lit,1);
    }
    bar(P(-1,1),P(1,1),lit,3);
    for(const x of [-1,0,1]){
     const [u,v]=P(x,1);
     g.fillStyle=lit;g.beginPath();g.arc(u,v,2.1,0,tau);g.fill();
    }
   }
   // A thin instrument disc at the mid-plane, like the marker in the
   // compression specimen. Its azimuth follows the local half twist.
   if(row===2){
    const angle=az+spin/2;
    const disk=(u,dy=0)=>[300+100*cos(u),357-height/2+100*depth*sin(u)+dy];
    const rim=series(48,u=>disk(u*Math.PI));
    path([...rim,...series(48,u=>disk((1-u)*Math.PI,4))],ice,1,grad(200,0,400,0,blue,pale,'#235082'));
    path(series(72,u=>disk(u*tau)),ice,1.1,grad(206,0,388,0,'#154984','#bde8fd','#4780ae'));
    path(series(16,u=>disk(Math.PI*.5+angle+.1*u)),gold,4);
   }
   const p=point(-1,1,row),q=point(-1,1,row+1);
   line(p,q,'#ffd39d',2.5);
  }
  platen(6,true);
  // The witness marks make the rotation legible even when viewed head-on.
  const y=357-height;
  const arc=series(36,u=>[300+120*sin(-1.15+u*(1.75+spin)),y-7-25*cos(-1.15+u*(1.75+spin))]);
  path(arc,grad(178,0,416,0,'#ffb26800',gold),2.6);
  const [x0,y0]=arc.at(-1);
  path([[x0-11,y0-8],[x0+4,y0+1],[x0-12,y0+4]],null,0,gold);
 }
 if(kind===0)eiffel();
 if(kind===1)clifton();
 if(kind===2)dragon(g,t);
 if(kind===5)coolingTower();

 if(kind===7)chiral();
 g.restore();
}

