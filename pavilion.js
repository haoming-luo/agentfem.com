// AgentFEM Pavilion. Parametric illustrations, not a structural analysis.
const artForms=(()=>{
 const pi=Math.PI, tau=2*pi, {sin,cos,pow,abs,sqrt,sign}=Math;
 const sub=(a,b)=>a.map((x,i)=>x-b[i]);
 const cross=([x,y,z],[a,b,c])=>[y*c-z*b,z*a-x*c,x*b-y*a];
 const unit=a=>{const l=Math.hypot(...a)||1;return a.map(x=>x/l)};
 const add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]);
 // Continuous coordinates across the 4 hips. Each horizontal ring is
 // a rectangle. At v=0 the short ends converge on the ridge.
 const tiers=[
  {X:2.06,Z:1.38,R:.54,H:1.15,rise:.80,curl:.40,lip:.046},
  {X:1.48,Z:.97,R:.55,H:1.94,rise:.72,curl:.275,lip:.039}
 ];
 function roof(i,s,u,v){
  const {X,Z,R,H,rise,curl}=tiers[i],k=2*u-1;
  const a=R+(X-R)*v,b=Z*v;
  const x=s%2?1:k,z=s%2?k:1;
  const sign=s<2?1:-1;
  // The corner line and the daylight at the ridge are shared by both pitches.
  const y=H+rise*(1-v)**2.2+curl*v**2.8*(.24*k*k+.76*k**6)
      +.067*(1-v)**3*(s%2?1:k**4);
  return [sign*a*x,y,sign*b*z];
 }
 function ring(i,s,u,v,dy=0){return add(roof(i,s,u,v),[0,dy,0])}
 function* shape(){
  let verts=[],tris=[];
  function grid(m,n,mat,fn,lines=[0,0]){
   const start=verts.length/11;
   for(let j=0;j<=n;j++)for(let i=0;i<=m;i++){
    const u=i/m,v=j/n,k=start+j*(m+1)+i;
    const delta=.0005;
    const du=()=>sub(fn(Math.min(1,u+delta),v),fn(Math.max(0,u-delta),v));
    const dv=()=>sub(fn(u,Math.min(1,v+delta)),fn(u,Math.max(0,v-delta)));
    const norm=mat===0?unit(cross(du(),dv())):[0,0,0];
    verts.push(...fn(u,v),u,v,lines[0],lines[1],mat,...norm);
    if(i&&j)tris.push(k-m-2,k-1,k,k,k-m-1,k-m-2);
   }
  }
  // Parallel transport along a short curve, plus circular cross section.
  function pipe(at,w,mat=3,n=20,sides=7){
   let prev,frames=[];
   for(let i=0;i<=n;i++){
    const t=i/n,p=at(t),d=unit(sub(at(Math.min(1,t+.0001)),at(Math.max(0,t-.0001))));
    const a=unit(cross(d,prev||(abs(d[1])<.94?[0,1,0]:[0,0,1]))),b=cross(a,d);
    frames.push([p,a,b]);prev=b;
   }
   grid(n,sides,mat,(u,v)=>{
    const [p,a,b]=frames[Math.round(u*n)],r=typeof w==='function'?w(u):w;
    return add(add(p,a,r*cos(tau*v)),b,r*sin(tau*v));
   })
  }
  function strut(p,q,w,mat=3,sides=7){pipe(u=>add(p,sub(q,p),u),w,mat,1,sides)}
  // A continuous edge beam, four raised hips and two glazed storeys.
  for(const [i,T] of tiers.entries()){
   const {R,H,rise,lip}=T;
   for(let s=0;s<4;s++){
    const face=(u,v)=>roof(i,s,u,v),long=s%2===0;
    grid(72,36,0,face,[long?(i?30:38):(i?16:22),i?12:15]);
    grid(80,1,3,(u,v)=>ring(i,s,u,1,-lip*v));
    pipe(t=>face(t,1),.012,3,72);
    pipe(t=>ring(i,s,t,1,-lip),.009,4,72);
    pipe(t=>ring(i,s,1,t,.012),.019,3,40,9);
    pipe(t=>ring(i,s,1,t,.032),.007,4,40);
    // Ribbon glazing lands on the exact roof surface, including corners.
    const at=i?.394:.535;
    const wall=(u,v)=>{
     const hi=face(u,at);
     const lo=[hi[0],.106,hi[2]];
     if(i){
      const B=tiers[0],along=Math.abs(hi[2])/B.Z,across=(Math.abs(hi[0])-B.R)/(B.X-B.R);
      const b=Math.max(along,across);
      const k=across>along?hi[2]/(B.Z*b):hi[0]/(B.R+(B.X-B.R)*b);
      lo[1]=roof(0,across>along?1:0,.5+.5*k,b)[1]-.012;
     }
     return add(lo,sub(hi,lo),v);
    };
    const N=long?(i?14:22):(i?7:14);
    grid(112,6,2,wall,[N,i?2:4]);
    for(let k=0;k<N;k++)strut(wall(k/N,0),wall(k/N,1),k%3?.007:.014,k%3?3:4);
    for(const v of (i?[.12,.84]:[.03,.73,.94]))pipe(t=>wall(t,v),.009,3,56,6);
    yield; // Keep a single roof face within a short idle slice.
    if(i)continue;
    // Branches pass into a continuous beam underneath the lower roof.
    pipe(t=>ring(i,s,t,.772,-.014),.023,3,56);
    for(const u of (long?[.08,.30,.70,.92]:[.24,.76])){
     const p=face(u,.772),foot=[p[0],.10,p[2]];
     const joint=[p[0],p[1]-.26,p[2]];
     strut(foot,p,t=>.035-.009*t,3,12);
     strut(foot,add(foot,[0,.076,0]),.054,4,12);
     for(const k of [-1,1])strut(joint,face(u+k*(long?.066:.10),.772),.015,4,8);
    }
   }
   // Short ridge with gentle lifted ends, capped in bronze.
   const ridge=u=>ring(i,0,u,0,.016);
   pipe(ridge,.029,3,64,12);
   pipe(t=>add(ridge(t),[0,.026,0]),.011,4,64);
   for(const end of [0,1])pipe(t=>add(ridge(end),[(2*end-1)*.074*t,.09*t*t,0]),t=>.029-.021*t,4,12);
  }
  // Recessed, stepped stone plinth, lit edges facing the atrium.
  function plinth(x,z,y,h,mat){
   grid(1,1,mat,(u,v)=>[x*(2*u-1),y+h,z*(2*v-1)]);
   for(let k of [-1,1]){
    grid(1,1,5,(u,v)=>[x*(2*u-1),y+h*v,k*z]);
    grid(1,1,5,(u,v)=>[k*x,y+h*v,z*(2*u-1)]);
    for(const s of [-1,1]){
     const p=[k*x,y+h,s*z];
     if(k===1)strut(p,[-k*x,y+h,s*z],.006,3);
     if(s===1)strut(p,[k*x,y+h,-s*z],.006,3);
    }
   }
  }
  plinth(2.01,1.35,-.036,.065,6);
  plinth(1.90,1.255,.03,.078,6);
  for(let i=0;i<3;i++)plinth(.70-.034*i,1.60-.121*i,-.065+i*.055,.055,6);
  return {verts:new Float32Array(verts),tris:new Uint32Array(tris)};
 }
const vs=`#version 300 es
 precision highp float;
 layout(location=0) in vec3 p;
 layout(location=1) in vec4 q;
 layout(location=2) in float m;
 layout(location=3) in vec3 normal;
 out vec3 N;
 uniform float time,aspect,ang,tilt,scale,center,mirror;
 out vec3 pos; out vec4 uv; out float material;
 void main(){
   vec3 v=p; float a=ang;
   N=normal;
   N.xz=mat2(cos(a),sin(a),-sin(a),cos(a))*N.xz;
   N.y*=mirror;
   N.yz=mat2(cos(tilt),sin(tilt),-sin(tilt),cos(tilt))*N.yz;
   v.xz=mat2(cos(a),sin(a),-sin(a),cos(a))*v.xz;
   v.y*=mirror; v.y-=center;
   v.yz=mat2(cos(tilt),sin(tilt),-sin(tilt),cos(tilt))*v.yz;
   pos=v; uv=q; material=m;
   gl_Position=vec4(v.x*scale/aspect,v.y*scale,-v.z*.12,1.);
 }`;
 const fs=`#version 300 es
 precision highp float;
 in vec3 N; in vec3 pos; in vec4 uv; in float material;
 uniform float time,mirror;
 out vec4 frag;
 float wire(float x,float w){float f=max(fwidth(x),.0001);return (1.-smoothstep(.0,f*w,abs(fract(x+.5)-.5)))*(1.-smoothstep(.36,.96,f));}
 void main(){
  vec3 n=normalize(cross(dFdx(pos),dFdy(pos)));
  if(material<.5&&length(N)>.01)n=normalize(N)*(N.z<0.?-1.:1.);
  vec3 ice=vec3(.77,.96,1.),sky=vec3(.20,.76,1.),gold=vec3(1.,.55,.21);
  vec3 L=normalize(vec3(-.4,.82,.38));
  float diffuse=max(0.,dot(n,L));
  float spec=pow(max(0.,dot(n,normalize(L+vec3(0.,0.,1.)))),19.);
  float rim=pow(1.-abs(n.z),2.);
  float band=pow(abs(sin(n.x*3.+n.y*4.+.15)),5.);
  vec3 c=vec3(.028,.12,.235)+vec3(.56,.69,.764)*diffuse+ice*(.64*spec+.22*band)+sky*.27*rim;
  vec2 st=uv.xy*uv.zw;
  float gx=wire(st.x,1.),gy=wire(st.y,1.);
  if(material<.5){
   float diag=wire(st.x+st.y, .8);
   float grid=max(max(gx,gy),.6*diag);
   float sweep=uv.y-time*1.50+.25+.07*cos(uv.x*6.283);
   float fade=smoothstep(0.,.13,time)*(1.-smoothstep(.82,1.,time));
   float hot=exp(-sweep*sweep*58.)*fade;
   vec3 dark=vec3(.022,.11,.24);
   c=mix(dark,c,.3+.7*smoothstep(-.12,.44,n.y));
   c=mix(c,vec3(.04,.52,.84),.3+.14*sin(uv.x*50.26));
   c=mix(c,vec3(.86,.944,1.),smoothstep(.31,1.,diffuse)*.50);
   c*=.78+.22*smoothstep(.12,.9,uv.y);
   c=mix(c,dark,grid*.46)+grid*sky*(.15+rim*.46);
   c+=ice*(.16*spec+.10*rim);
   c=mix(c,vec3(1.,.43,.12),hot*.39);
   c+=vec3(1.,.69,.28)*hot*(.19+.43*grid)+ice*fade*exp(-sweep*sweep*1800.)*.56;
  }else if(material<2.5){
   
   float streak=pow(.5+.5*sin(st.x*2.13+1.4*sin(time*6.283)),7.);
   c=mix(vec3(.009,.033,.09),vec3(.02,.29,.49),streak*.45+rim*.40);
   c+=ice*(.15*gx+.11*gy)+sky*.16*uv.y;
   c+=gold*(1.-smoothstep(.03,.48,uv.y))*(.16+.39*step(.42,fract(sin(floor(st.x)*.13)*153.)));
  }else if(material<3.5){
   c=c*vec3(.92,.99,1.)+ice*(.16*band+.06)+vec3(1.,.51,.23)*max(0.,-n.y)*.24;
  }else if(material<4.5)c=gold*(.88+.35*band)+ice*(.58*spec+.12*rim);
  else if(material<5.5)c=vec3(.058,.16,.27)+rim*sky*.28;
  else c=vec3(.025,.07,.136)+ice*.085;
  float alpha=1.;
  if(mirror<0.){
   float h=gl_FragCoord.y;
   float water=fract(sin(dot(floor(vec2(gl_FragCoord.x/36.,h)),vec2(11.13,92.7)))*763.41);
   alpha=(.08+.23*water)*smoothstep(-1.95,-.72,pos.y);
  }
  frag=vec4(c,alpha);
 }`;
 // Build before the pavilion enters the mask. A direct swipe can finish
 // the pending iterator synchronously, without constructing the mesh twice.
 let mesh=null,prepared=null;
 const advance=()=>{
  const stage=mesh.next();
  if(stage.done)mesh=null;
  return stage.value;
 };
 function prepare(){
  if(mesh||!window.requestIdleCallback)return;
  mesh=shape();
  const step=deadline=>{
   if(!mesh)return;
   if(deadline.timeRemaining()>7)prepared=advance();
   if(mesh)window.requestIdleCallback(step);
  };
  window.requestIdleCallback(step);
 }
 function engine(c){
  const gl=c.getContext('webgl2',{alpha:true,antialias:true,premultipliedAlpha:false,preserveDrawingBuffer:true});
  if(!gl){mesh=prepared=null;return fallback(c)}
  const pr=gl.createProgram();
  for(const [type,source] of [[gl.VERTEX_SHADER,vs],[gl.FRAGMENT_SHADER,fs]]){
   const sh=gl.createShader(type);gl.shaderSource(sh,source);gl.compileShader(sh);
   if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(sh));
   gl.attachShader(pr,sh);
  }
  gl.linkProgram(pr);if(!gl.getProgramParameter(pr,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(pr));
  gl.useProgram(pr); gl.enable(gl.DEPTH_TEST);gl.depthFunc(gl.LEQUAL);
  const params=Object.fromEntries(['time','aspect','scale','center','ang','tilt','mirror'].map(n=>[n,gl.getUniformLocation(pr,n)]));
  const vertex=gl.createBuffer(),index=gl.createBuffer();
  let data=prepared;
  prepared=null;
  if(!data){mesh??=shape();while(!data)data=advance()}
  const count=data.tris.length;
  gl.bindBuffer(gl.ARRAY_BUFFER,vertex);gl.bufferData(gl.ARRAY_BUFFER,data.verts,gl.STATIC_DRAW);
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,index);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,data.tris,gl.STATIC_DRAW);
  for(const [k,n,o] of [[0,3,0],[1,4,12],[2,1,28],[3,3,32]]){
   gl.vertexAttribPointer(k,n,gl.FLOAT,false,44,o);gl.enableVertexAttribArray(k);
  }
  return (t,cam)=>{
   gl.viewport(0,0,c.width,c.height);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
   for(const [key,value] of Object.entries(cam))gl.uniform1f(params[key],value);
   {
    gl.uniform1f(params.mirror,-1);gl.drawElements(gl.TRIANGLES,count,gl.UNSIGNED_INT,0);
    gl.clear(gl.DEPTH_BUFFER_BIT);
   }
   gl.uniform1f(params.mirror,1);gl.drawElements(gl.TRIANGLES,count,gl.UNSIGNED_INT,0);
  }
 }
 function fallback(c){
  const ctx=c.getContext('2d');
  return (t,{scale,ang,tilt,center})=>{
   const p=([x,y,z])=>[x*cos(ang)-z*sin(ang),(center-y)*cos(tilt)+(x*sin(ang)+z*cos(ang))*sin(tilt)];
   const sc=c.height*scale*.5;
   ctx.setTransform(1,0,0,1,0,0);ctx.clearRect(0,0,c.width,c.height);
   ctx.setTransform(sc,0,0,sc,c.width*.5,c.height*.5);
   const line=(pts,col,w,fill)=>{ctx.beginPath();for(const a of pts)ctx.lineTo(...p(a));if(fill){ctx.fillStyle=fill;ctx.fill()}ctx.lineWidth=w;ctx.strokeStyle=col;ctx.stroke()};
   const series=fn=>Array.from({length:41},(_,k)=>fn(k/40));
   const sides=[0,1,2,3].sort((a,b)=>cos(ang-a*pi/2)-cos(ang-b*pi/2));
   line([[-2,0,-1.3],[2,0,-1.3],[2,0,1.3],[-2,0,1.3],[-2,0,-1.3]],'#6abcd9',.014,'#102d46');
   for(let i=0;i<2;i++){
    for(const s of sides)for(let j=0;j<=14;j++){
     const a=roof(i,s,j/14,i?.39:.58);
     line([[a[0],i?1.55:0,a[2]],a],j%3?'#5788a6':'#f5b776',.017)
    }
    for(const s of sides){
     const f=(u,v)=>roof(i,s,u,v);
     line([...series(u=>f(u,1)),...series(v=>f(1,1-v)),...series(u=>f(1-u,0)),...series(v=>f(0,v))],'#bef6ff',.018,'#195580');
     for(let j=0;j<=22;j++)line(series(v=>f(j/22,v)),'#92cefe',.008);
     for(let j=0;j<=16;j++)line(series(u=>f(u,j/16)),abs(j-16*t)<1.5?'#ffc57e':'#6abafa',.015);
    }
   }
  }
 }
 function renderer(canvas){
  let draw=engine(canvas);
  canvas.addEventListener('webglcontextlost',ev=>ev.preventDefault());
  canvas.addEventListener('webglcontextrestored',()=>{draw=engine(canvas)});
  return (t,angle=0,tilt=0)=>{
   const aspect=canvas.width/canvas.height;
   const elevation=tilt+.24+.032*sin(t*tau);
   const scale=Math.min(1/(1.86+1.08*Math.max(0,sin(tilt+.272)-.27)),aspect/2.69);
   draw(t,{aspect,scale,time:t,center:1.11,
    ang:angle-.41+.115*sin(t*tau),tilt:elevation});
  }
 }
 renderer.prepare=prepare;
 return renderer;
})();
// The rail owns time, dragging and visibility. Use one context across loops.
const pavilionViews=new WeakMap();
if(typeof window!=='undefined')artForms.prepare();
export function pavilion(canvas,t){
 const w=canvas.clientWidth,h=canvas.clientHeight;
 if(!w||!h)return;
 const density=Math.min(3,1400/Math.max(w,h),Math.max(2,devicePixelRatio||1));
 const width=Math.round(w*density),height=Math.round(h*density);
 if(canvas.width!==width||canvas.height!==height){
  canvas.width=width;canvas.height=height;
 }
 let paint=pavilionViews.get(canvas);
 if(!paint){
  paint=artForms(canvas);
  pavilionViews.set(canvas,paint);
 }
 paint(t);
}
