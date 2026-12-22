// 0.5.5 shell samples. Read original connectivity, not a fitted animation.
function unpackSheet(buffer){
 const [n,m,count,nv,nf]=new Uint32Array(buffer,0,5);
 let pos=20;
 const take=(T,num)=>{
  const a=new T(buffer,pos,num);pos+=a.byteLength;return a;
 };
 const path=take(Float32Array,count*(nv?9:1)),cells=take(Uint16Array,4*m);
 const xyz=take(Int16Array,n*3*count),strain=take(Uint16Array,m*count);
 for(let i=n*3;i<xyz.length;i++)xyz[i]+=xyz[i-3*n];
 for(let i=m;i<strain.length;i++)strain[i]+=strain[i-m];
 const punch=nv?take(Float32Array,nv*3):null,facets=take(Uint16Array,nf*3);
 if(pos!==buffer.byteLength)throw Error('Invalid forming data');
 return {path,n,m,count,cells,xyz,strain,punch,facets};
}
// Map playback progress to the fractional sample index along a tool path.
// The parameter is travel distance, not simulation time. Backtracking during
// release contributes positive distance; never sort by height.
function strokeMap(positions) {
  if (positions.length < 2 || !positions.every(Number.isFinite)) throw Error('Invalid stroke');
  const last=positions.length-1;
  const arc=new Float64Array(last+1);
  for(let i=1;i<=last;i++)arc[i]=arc[i-1]+Math.abs(positions[i]-positions[i-1]);
  const length=arc[last];
  // Preserve seating frames with the same tool coordinate.
  if(length)for(let i=1;i<=last;i++)arc[i]=arc[i]/length*.96+i/last*.04;
  return p=>{
    if(p<=0)return 0;
    if(p>=1)return last;
    if(!length)return p*last;
    let lo=0,hi=last;
    while(hi-lo>1) {
      const mid=(lo+hi)>>1;
      if(arc[mid]<p)lo=mid;else hi=mid;
    }
    return lo+(p-arc[lo])/(arc[hi]-arc[lo]);
  };
}

function sheetRenderer(canvas,sheet,gl){
 const {path,n,m,count,cells,xyz,strain,punch,facets}=sheet;
 const press=canvas.id==='press',cup=canvas.id==='cup';
 const timeAt=strokeMap(press?path.filter((_,i)=>i%9===2):path);
 const ctx=gl?null:canvas.getContext('2d');
 const verts=new Float32Array((m*6+facets.length+(press?2*100*12:0))*6);
 let program,buffer,uniforms;
 if(gl){
  program=gl.createProgram();
  function shader(type,src){
   const s=gl.createShader(type);
   gl.shaderSource(s,'#version 300 es\nprecision highp float;\n'+src);gl.compileShader(s);
   if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));
   gl.attachShader(program,s);
  }
  shader(gl.VERTEX_SHADER,`
    layout(location=0) in vec4 node;
    layout(location=1) in vec2 uv;
    uniform vec2 turn, scale;
    uniform float shift;
    uniform vec3 toolTravel;
    out vec3 eye; out vec2 edge; out float value;
    void main(){
     vec2 xy=node.xy*vec2((gl_InstanceID&1)==0?1.:-1.,(gl_InstanceID&2)==0?1.:-1.);
     vec2 c=cos(turn),s=sin(turn);
     float v=xy.x*s.x+xy.y*c.x;
     // The punch (-2) and the two fixed-x rollers (-1 / -3) move rigidly.
     // Their z translations are from three different archived coordinates.
     float z=node.z;
     if(node.w < 0.0)z += node.w == -2.0 ? toolTravel.x : (node.x < 0.0 ? toolTravel.y : toolTravel.z);
     eye=vec3(xy.x*c.x-xy.y*s.x, v*s.y+z*c.y, v*c.y-z*s.y);
     gl_Position=vec4(eye.xy*scale+vec2(0.,shift),-eye.z/180.,1.);
     edge=uv;value=node.w;
    }`);
  shader(gl.FRAGMENT_SHADER,`
    in vec3 eye; in vec2 edge; in float value;
    uniform float reveal;
    out vec4 color;
    vec3 paint(float h){
     vec3 a=mix(vec3(.075,.22,.55),vec3(.035,.68,.94),smoothstep(.0,.31,h));
     a=mix(a,vec3(.12,.93,.81),smoothstep(.25,.47,h));
     a=mix(a,vec3(1.,.83,.34),smoothstep(.43,.65,h));
     return mix(a,vec3(1.,.18,.085),smoothstep(.62,.98,h));
    }
    void main(){
     vec3 normal=normalize(cross(dFdx(eye),dFdy(eye)));
     float stripe=pow(abs(dot(normal,normalize(vec3(.3,.75,.58)))),12.);
     float rim=pow(1.-abs(normal.z),3.);
     vec2 a=min(edge,1.-edge)/max(fwidth(edge),vec2(.0001));
     float line=1.-smoothstep(.02,1.0,min(a.x,a.y));
     vec3 rgb=paint(value)*(.86+.28*normal.y+.13*normal.x)+vec3(.24,.35,.49)*stripe+.12*rim;
     rgb=mix(rgb,vec3(.03,.1,.23),.58*line);
     if(reveal<1.){
      // Studio reflection on the *same* blank. Transfer to the archived
      // scalar field before the caption reaches the reading position.
      float axis=(eye.x+.62*eye.y)*.009;
      float width=axis+.34-.5*reveal+normal.x*.43;
      float light=.20+.40*exp(-6.*width*width)+.25*exp(-80.*width*width)
                 +.23*smoothstep(.46,.97,axis)+.06*normal.y;
      vec3 blank=mix(vec3(.035,.091,.17),vec3(.94,.98,1.),light);
      blank*=1.-line*.33;
      rgb=mix(blank,rgb,smoothstep(-.26,.26,2.7*reveal-1.35-axis));
     }
     if(value< -2.5){
      // Polar coordinates on the end face of the illustrative roller.
      // A machined rim catches the light; the disk is not an extra part.
      float radius=length(edge);
      float width=max(fwidth(radius),.002);
      vec2 axis=vec2(.82,.572);
      float direction=dot(edge,axis);
      float gloss=direction*direction/(radius*radius+.005);
      float edgeLight=smoothstep(.91-width,.96+width,radius);
      float l=.27+.28*gloss+.10*direction+.08*(1.-radius);
      rgb=mix(vec3(.065,.115,.19),vec3(.82,.91,1.),l);
      rgb=mix(rgb,vec3(.70,.82,.97)*(.46+.65*gloss+.15*direction),edgeLight);
     }else if(value< -1.5){
      // Copper tooling. Soften subpixel grid lines on the small punch.
      float ridge=1.-smoothstep(.05,1.03,min(min(a.x,a.y),abs(1.-edge.x-edge.y)/max(.0001,fwidth(edge.x+edge.y))));
      vec3 copper=vec3(1.,.54,.19);
      rgb=copper*(.39+.50*normal.y+.33*normal.z)+vec3(.55,.47,.33)*stripe+.22*rim;
      rgb*=1.-.21*ridge;
     }else if(value<0.){
      // The cylindrical side uses a continuous radial normal to avoid
      // flickering specular facets on a slow camera turn.
      float t=dot(edge,vec2(.94,.34));
      float reflection=.21+.25*(1.-t*t)+.39*exp(-12.*(t-.44)*(t-.44))
                     +.34*exp(-130.*(t+.37)*(t+.37))+.18*rim;
      rgb=mix(vec3(.02,.055,.12),vec3(.94,.98,1.),reflection);
     }
     color=vec4(rgb,1.);
    }`);
  gl.linkProgram(program);
  if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
  gl.useProgram(program);
  uniforms=Object.fromEntries(['turn','scale','shift','reveal','toolTravel'].map(key=>[key,gl.getUniformLocation(program,key)]));
  buffer=gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER,buffer);
  gl.vertexAttribPointer(0,4,gl.FLOAT,false,24,0);gl.enableVertexAttribArray(0);
  gl.vertexAttribPointer(1,2,gl.FLOAT,false,24,16);gl.enableVertexAttribArray(1);
  gl.enable(gl.DEPTH_TEST);
 }
 const order=[0,1,3,2,3,1];
 const xuv=[0,1,1,0],yuv=[0,0,1,1];
 let k=0;
 function add(x,y,z,f,u,v){
  verts[k++]=x;verts[k++]=y;verts[k++]=z;
  verts[k++]=f;verts[k++]=u;verts[k++]=v;
 }
 function tools(){
  for(let i=0;i<facets.length;i++){
   const j=facets[i]*3;
   add(punch[j],punch[j+1],punch[j+2],-2,+(i%3===1),+(i%3===2));
  }
  for(let id=1;id<=2;id++){
   const x=id===1?-35:35,z=-6.52;
   for(let j=0;j<100;j++){
    const ring=t=>[x+6*Math.cos(t*Math.PI/50),z+6*Math.sin(t*Math.PI/50)];
    const [ax,az]=ring(j),[bx,bz]=ring(j+1);
    for(const dir of [-48,48]){
     add(x,dir,z,-3,0,0);add(ax,dir,az,-3,(ax-x)/6,(az-z)/6);add(bx,dir,bz,-3,(bx-x)/6,(bz-z)/6);
    }
    for(const i of order){
     const rx=xuv[i]?ax:bx,rz=xuv[i]?az:bz;
     add(rx,yuv[i]?48:-48,rz,-1,(rx-x)/6,(rz-z)/6);
    }
   }
  }
 }
 // Keep the rigid tooling at the end of the vertex buffer. During a stroke
 // only the deforming sheet prefix changes. A resize or lighting change
 // at the same sample doesn't need a new buffer upload.
 const sheetFloats=m*36;
 if(gl){
  if(press){k=sheetFloats;tools()}
  gl.bufferData(gl.ARRAY_BUFFER,verts,gl.DYNAMIC_DRAW);
 }
 let lastFrame=-1;
 function updateSheet(lo,hi,mix){
  k=0;
  for(let face=0;face<m;face++){
   const field=mix(strain[lo*m+face],strain[hi*m+face])/65535/(cup?1:.54);
   for(const i of order){
    const idx=cells[face*4+i]*3;
    const a=lo*3*n+idx,b=hi*3*n+idx;
    const z=mix(xyz[a+2],xyz[b+2])/320;
    add(mix(xyz[a],xyz[b])/320,mix(xyz[a+1],xyz[b+1])/320,z,press?Math.max(0,(.1-z)/4.2):field,xuv[i],yuv[i]);
   }
  }
  if(gl)gl.bufferSubData(gl.ARRAY_BUFFER,0,verts,0,sheetFloats);
 }
 return (progress,reveal)=>{
  const ratio=Math.min(2,devicePixelRatio||1);
  const w=Math.round(canvas.clientWidth*ratio),h=Math.round(canvas.clientHeight*ratio);
  if(!w||!h)return;
  if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}
  const frame=timeAt(progress),lo=Math.floor(frame),hi=Math.ceil(frame);
  const mix=(a,b)=>a+(b-a)*(frame-lo);
  const stroke=mix(path[lo],path[hi]);
  if(cup){
   const readout=document.getElementById('travel'),label=stroke.toFixed(1)+' mm';
   if(readout.textContent!==label)readout.textContent=label;
  }
  const yaw=press?-.55+progress*.42:cup?.23+progress*.46:.38+progress*.91;
  const pitch=press?-.46:cup?.39+.11*progress:.46;
  const scale=press?Math.min(w/168,h/100):cup?Math.min(w/(199+progress*8),h/125):Math.min(w/130,h/89);
  const sx=2*scale/w,sy=(press?2:-2)*scale/h;
  const shift=press?.02:sy*stroke*.48;
  if(frame!==lastFrame){
   updateSheet(lo,hi,mix);
   lastFrame=frame;
   if(press&&gl){
    const travel=j=>mix(path[lo*9+j],path[hi*9+j]);
    gl.uniform3f(uniforms.toolTravel,travel(2),travel(5),travel(8));
   }
  }
  if(gl){
   gl.viewport(0,0,w,h);
   gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
   gl.uniform2f(uniforms.turn,yaw,pitch);
   gl.uniform2f(uniforms.scale,sx,sy);
   gl.uniform1f(uniforms.shift,shift);
   gl.uniform1f(uniforms.reveal,reveal);
   gl.drawArraysInstanced(gl.TRIANGLES,0,verts.length/6,press?1:4);
   return;
  }
  // Recover the four shell nodes from the two display triangles (0,1,3 / 2,3,1).
  // Drawing their shared diagonal would imply a different finite-element mesh.
  const faces=[],ca=Math.cos(yaw),sa=Math.sin(yaw),cp=Math.cos(pitch),sp=Math.sin(pitch);
  const corners=[0,6,18,12];
  for(let copy=0;copy<4;copy++)for(let i=0;i<k;i+=36){
   const p=[];let depth=0;
   for(const offset of corners){
    const j=i+offset,x=verts[j]*(copy&1?-1:1),y=verts[j+1]*(copy&2?-1:1),z=verts[j+2];
    const v=x*sa+y*ca;
    depth+=v*cp-z*sp;
    p.push(w*.5*(1+(x*ca-y*sa)*sx),h*.5*(1-shift-(v*sp+z*cp)*sy));
   }
   faces.push([depth,p,verts[i+3]]);
  }
  ctx.clearRect(0,0,w,h);
  ctx.lineWidth=.72*ratio;ctx.strokeStyle='#0316328a';ctx.lineJoin='round';
  const blank=ctx.createLinearGradient(0,0,w,h*.45);
  blank.addColorStop(0,'#1c344e');blank.addColorStop(.34,'#dcefff');
  blank.addColorStop(.56,'#5f81a3');blank.addColorStop(.88,'#d5eaff');blank.addColorStop(1,'#587799');
  for(const [,p,f] of faces.sort((a,b)=>a[0]-b[0])){
   ctx.beginPath();ctx.moveTo(p[0],p[1]);ctx.lineTo(p[2],p[3]);ctx.lineTo(p[4],p[5]);ctx.lineTo(p[6],p[7]);ctx.closePath();
   if(reveal<1){ctx.fillStyle=blank;ctx.fill()}
   if(reveal>0){
    ctx.globalAlpha=reveal;
    ctx.fillStyle=sheetRamp[Math.min(255,Math.round(255*f))];
    ctx.fill();ctx.globalAlpha=1;
   }
   ctx.stroke();
  }
 };
}

// Sample the same unlit transfer function as paint() in the fragment shader.
const sheetRamp=Array.from({length:256},(_,i)=>{
 const rgb=[.075,.22,.55];
 for(const [lo,hi,...color] of [[0,.31,.035,.68,.94],[.25,.47,.12,.93,.81],[.43,.65,1,.83,.34],[.62,.98,1,.18,.085]]){
  const t=Math.min(1,Math.max(0,(i/255-lo)/(hi-lo)));
  for(let j=0;j<3;j++)rgb[j]+=(color[j]-rgb[j])*t*t*(3-2*t);
 }
 return 'rgb('+rgb.map(v=>Math.round(v*255)).join(',')+')';
});

// A single clock owns one specimen. Scroll controls visibility, never stroke.
function strokeAt(ms) {
 const u=Math.max(0,Math.min(1,ms/3450));
 return u*u*(3-2*u);
}
export function forming(get,still){
 const reduce=matchMedia('(prefers-reduced-motion: reduce)');
 const hero=document.getElementById('home'),wave=document.getElementById('pulse');
 const controls=hero.querySelector('.waveControls'),header=document.querySelector('header');
 const bound=x=>Math.max(0,Math.min(1,x));
 const ease=v=>{const k=bound(v);return k*k*(3-2*k)};
 let pending=0;
 function handoff(){
  pending=0;
  const rect=hero.getBoundingClientRect();
  const into=reduce.matches?0:bound(-rect.top/rect.height);
  const drift=innerHeight*Math.sin(Math.PI*into)*(innerWidth>850?.15:.035);
  const cut=into>0&&into<.92?Math.round(header.offsetHeight-rect.top-wave.offsetTop-drift):0;
  wave.toggleAttribute('data-veiled',cut>0);
  if(cut>0)wave.style.setProperty('--cut',cut+'px');
  else wave.style.removeProperty('--cut');
  wave.style.transform='translateY('+drift+'px)';
  wave.style.opacity=1-ease((into-.38)/.54);
  controls.style.setProperty('--intro',1-ease((into-.05)/.27));
  controls.toggleAttribute('inert',into>.32);
 }
 function request(){if(!pending)pending=requestAnimationFrame(handoff)}
 addEventListener('scroll',request,{passive:true});addEventListener('resize',request);
 reduce.addEventListener('change',request);handoff();

 const deck=document.querySelector('.showroom'),track=deck.querySelector('.slides');
 const play=document.getElementById('sheetPlay'),film=document.getElementById('film');
 const slides=[...track.querySelectorAll('.metal')].map((fig,i)=>({
  fig,canvas:fig.querySelector('canvas'),bar:deck.querySelectorAll('.ticks i')[i]
 }));
 let current=0,visible=false,paused=reduce.matches,elapsed=paused?3450:0;
 let ticket=0,last=null,hold=0,touch;
 function paint(){
  const {draw,bar,canvas,fig}=slides[current];
  const p=strokeAt(elapsed);
  if(draw&&!fig.classList.contains('snapshot')&&canvas.clientWidth&&canvas.clientHeight){
   try{
    draw(canvas.id==='press'?.5*p:p,canvas.id==='cup'?ease(elapsed/900):1);
    if(!fig.classList.contains('painted'))fig.classList.add('painted');
   }catch{still(canvas)}
  }
  bar.style.setProperty('--played',Math.max(.08,p));
 }
 function playable(){return visible&&!document.hidden&&!film.open&&!paused}
 function sync(){
  const slide=slides[current];
  play.dataset.paused=String(paused);
  if(!playable()||!slide.ready){
   cancelAnimationFrame(ticket);ticket=0;last=null;clearTimeout(hold);hold=0;return;
  }
  if(ticket||hold)return;
  const next=slides[(current+1)%slides.length];
  if(elapsed>=1700&&!next.loading)prepare(next);
  if(elapsed>=3450){
   // Keep the last rendered frame until its successor can paint.
   if(!next.ready)return;
   const dwell=slide.fig.classList.contains('snapshot')?2800:80;
   hold=setTimeout(()=>{hold=0;if(playable())select(1)},dwell);
  }else ticket=requestAnimationFrame(frame);
 }
 function frame(now){
  ticket=0;
  if(!playable())return;
  elapsed+=last===null?0:Math.max(0,Math.min(55,now-last));last=now;
  paint();sync();
 }
 async function prepare(s){
  if(s.loading)return;
  s.loading=true;
  const {canvas,fig}=s,id=canvas.id;
  try{
   const r=await get(id+'.gz');
   const bytes=new Uint8Array(await r.arrayBuffer());
   const data=bytes[0]===31?await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer():bytes.buffer;
   const gl=canvas.getContext('webgl2',{alpha:true,antialias:true});
   if(!gl&&(id==='press'||!reduce.matches))still(canvas);
   else s.draw=sheetRenderer(canvas,unpackSheet(data),gl);
  }catch{still(canvas)}
  s.ready=true;
  if(slides[current]===s){
   if(fig.classList.contains('snapshot'))elapsed=3450;
   paint();sync();
  }else if(s===slides[(current+1)%slides.length]&&elapsed>=3450)sync();
 }
 function select(dir){
  const old=slides[current];
  for(const {fig} of slides)for(const a of fig.getAnimations())a.cancel();
  clearTimeout(hold);hold=0;last=null;
  old.fig.removeAttribute('data-active');old.fig.inert=true;old.fig.setAttribute('aria-hidden','true');
  old.bar.classList.remove('current');old.bar.style.removeProperty('--played');
  current=(current+dir+slides.length)%slides.length;
  const slide=slides[current],fig=slide.fig;
  fig.setAttribute('data-active','');fig.inert=false;fig.removeAttribute('aria-hidden');
  slide.bar.classList.add('current');
  paused=reduce.matches;
  elapsed=paused||fig.classList.contains('snapshot')?3450:0;
  prepare(slide);paint();sync();
  if(!reduce.matches){
   const opts={duration:300,easing:'cubic-bezier(.23,.73,.26,1)'};
   old.fig.animate([{opacity:1,visibility:'visible'},{opacity:0,visibility:'visible',transform:'translateX('+(-14*dir)+'%)'}],opts);
   fig.animate([{opacity:0,transform:'translateX('+(16*dir)+'%)'},{opacity:1,transform:'none'}],opts);
  }
 }
 slides[0].bar.classList.add('current');
 deck.querySelector('.left').onclick=()=>select(-1);
 deck.querySelector('.right').onclick=()=>select(1);
 deck.onkeydown=e=>{
  if(e.key==='ArrowLeft'||e.key==='ArrowRight'){e.preventDefault();select(e.key==='ArrowLeft'?-1:1)}
 };
 track.onpointerdown=e=>{
  if(e.target.closest('button')||!e.isPrimary||e.button!==0)return;
  touch=[e.clientX,e.clientY];track.setPointerCapture(e.pointerId);
 };
 track.onpointerup=e=>{
  if(!touch||!e.isPrimary)return;
  const dx=e.clientX-touch[0],dy=e.clientY-touch[1];touch=null;
  if(Math.abs(dx)>Math.max(36,1.5*Math.abs(dy)))select(dx<0?1:-1);
 };
 track.onpointercancel=()=>touch=null;
 play.onclick=()=>{
  if(paused&&elapsed>=3450){
   if(slides[current].fig.classList.contains('snapshot')){select(1);return}
   elapsed=0;
  }
  paused=!paused;sync();
 };
 new IntersectionObserver(([e],observer)=>{
  if(e.isIntersecting){prepare(slides[current]);observer.disconnect()}
 },{rootMargin:'900px 0px'}).observe(track);
 new IntersectionObserver(([e])=>{
  visible=e.intersectionRatio>=.46;sync();
 },{threshold:[0,.46]}).observe(track);
 document.addEventListener('visibilitychange',sync);
 film.addEventListener('close',sync);
 film.addEventListener('toggle',sync);
 new ResizeObserver(paint).observe(track);
 reduce.addEventListener('change',()=>{
  paused=reduce.matches;elapsed=paused?3450:0;paint();sync();
 });
 sync();
}
