// Use the archived surface triangles, nodal displacements in m and an orthographic camera.
// The opening sweep and all comparisons share the same camera and range.
const colors=[[37,69,198],[0,143,238],[0,207,212],[255,218,84],[255,86,47]];
const initial=[-.51,.39];
// A shared display factor; scalar colors and readouts stay in physical units.
const magnification=800;
function pack({points,triangles,displacement},max){
 const field=displacement.map(v=>Math.hypot(...v)*1e6/max);
 const a=new Float32Array(triangles.length*30);
 let k=0;
 for(const tri of triangles)for(let i=0;i<3;i++){
  const j=tri[i], [x,y,z]=points[j];
  a.set([x,y,z-.0945,field[j],+(i===0),+(i===1),+(i===2),...displacement[j]],k);
  k+=10;
 }
 return a;
}
function renderer(canvas){
 const gl=canvas.getContext('webgl2',{alpha:true,antialias:true});
 if(!gl)return software(canvas);
 const program=gl.createProgram();
 function attach(type,source){
  const shader=gl.createShader(type);
  gl.shaderSource(shader,'#version 300 es\n'+source);
  gl.compileShader(shader);
  if(!gl.getShaderParameter(shader,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(shader));
  gl.attachShader(program,shader);
 }
 attach(gl.VERTEX_SHADER,`
 in vec3 reference; in vec3 displacement; uniform float amount; in float field; in vec3 corner;
 uniform vec2 turn; uniform vec2 scale;
 out vec3 eye; out float ratio; out vec3 edge;
 void main(){
  vec2 c=cos(turn),s=sin(turn);
  vec3 pos=reference+displacement*amount*${magnification}.0;
  float v=s.x*pos.x+c.x*pos.y;
  eye=vec3(c.x*pos.x-s.x*pos.y, c.y*pos.z+s.y*v, c.y*v-s.y*pos.z);
  gl_Position=vec4(eye.xy*scale,eye.z*3.,1.);
  ratio=field;edge=corner;
 }`);
 attach(gl.FRAGMENT_SHADER,`
 precision highp float;
 in vec3 eye; in float ratio; in vec3 edge;
 uniform vec3 ramp[5]; uniform float amount; uniform float pixel; uniform float seam;
 out vec4 frag;
 void main(){
  vec3 normal=normalize(cross(dFdx(eye),dFdy(eye)));
  float t=clamp(ratio*4.,0.,3.9999);
  vec3 color=mix(ramp[int(t)],ramp[int(t)+1],fract(t));
  float lit=abs(dot(normal,normalize(vec3(.42,-.83,1.))));
  float field=smoothstep(eye.x-.04,eye.x+.04,amount*.50-.25);
  if(seam>=0.)field*=smoothstep(0.,22.*pixel,abs(gl_FragCoord.x-seam));
  vec3 e=smoothstep(vec3(0.),fwidth(edge)*pixel*mix(.96,.49,field),edge);
  float line=1.-min(e.x,min(e.y,e.z));
  vec3 fill=mix(mix(vec3(.55,.69,.86),vec3(.95,.98,1.),lit),color*(.81+.23*lit),field);
  frag=vec4(mix(fill,vec3(.02,.09,.19),line*mix(.84,.31,field)),1.);
 }`);
 gl.linkProgram(program);
 if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
 gl.useProgram(program);
 const buffers=new Map();
 function bind(data){
  if(buffers.has(data)){gl.bindVertexArray(buffers.get(data));return}
  const vao=gl.createVertexArray();
  gl.bindVertexArray(vao);
  buffers.set(data,vao);
  gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer());
  gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW);
 for(const [name,n,offset] of [['reference',3,0],['displacement',3,7],['field',1,3],['corner',3,4]]){
  const id=gl.getAttribLocation(program,name);gl.enableVertexAttribArray(id);gl.vertexAttribPointer(id,n,gl.FLOAT,false,40,offset*4);
 }
 }
 const u=key=>gl.getUniformLocation(program,key);
 gl.uniform3fv(u('ramp[0]'),colors.flat().map(i=>i/255));
 gl.enable(gl.DEPTH_TEST);
 const paint=(data,w,h,az,el,mesh,dpr,scale,old,progress)=>{
  gl.viewport(0,0,w,h);
  gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  gl.uniform2f(u('turn'),az,el);gl.uniform2f(u('scale'),2*scale/w,2*scale/h);
  gl.uniform1f(u('amount'),mesh);gl.uniform1f(u('pixel'),dpr);
  // Reveal two *stored* geometries through complementary apertures.
  // Never interpolate the shapes, the displacement samples or the readouts.
  gl.uniform1f(u('seam'),old?w*progress:-1);
  if(old){
   const edge=Math.round(w*progress);
   gl.enable(gl.SCISSOR_TEST);
   gl.scissor(edge,0,w-edge,h);
   bind(old);gl.drawArrays(gl.TRIANGLES,0,old.length/10);
   gl.scissor(0,0,edge,h);
  }
  bind(data);gl.drawArrays(gl.TRIANGLES,0,data.length/10);
  if(old)gl.disable(gl.SCISSOR_TEST);
 };
 paint.gpu=true;
 return paint;
}
// Lightweight fallback for browsers without GPU acceleration, with the same field and mesh.
function software(canvas){
 const ctx=canvas.getContext('2d');
 return (data,w,h,az,el,mesh,dpr,scale)=>{
  mesh=mesh<.5;
  const ca=Math.cos(az),sa=Math.sin(az),ce=Math.cos(el),se=Math.sin(el);
  const faces=[];
  for(let k=0;k<data.length;k+=30){
   const p=[];let depth=0,t=0;
   for(let i=k;i<k+30;i+=10){
    const factor=mesh?0:magnification;
    const x=data[i]+factor*data[i+7],y=data[i+1]+factor*data[i+8],z=data[i+2]+factor*data[i+9],v=sa*x+ca*y;
    p.push(w/2+(ca*x-sa*y)*scale,h/2-(ce*z+se*v)*scale);
    depth+=ce*v-se*z;t+=data[i+3]*4/3;
   }
   faces.push({p,depth,t});
  }
  ctx.clearRect(0,0,w,h);ctx.lineWidth=dpr*(mesh?.78:.43);
  for(const {p,t,depth} of faces.sort((a,b)=>b.depth-a.depth)){
   const i=Math.min(3,Math.floor(t)),v=t-i;
   const rgb=colors[i].map((c,j)=>Math.round(c*(1-v)+colors[i+1][j]*v));
   ctx.fillStyle=mesh?'hsl(214 50% '+(83+depth*20)+'%)':'rgb('+rgb.join(',')+')';
   ctx.strokeStyle=mesh?'#234978':'#1e3c6e66';
   ctx.beginPath();ctx.moveTo(p[0],p[1]);ctx.lineTo(p[2],p[3]);ctx.lineTo(p[4],p[5]);ctx.closePath();ctx.fill();ctx.stroke();
  }
 };
}

export function viewer(canvas,models,max){
 const render=renderer(canvas);
 const packed=models.map(s=>pack(s,max));
 let [az,el]=initial,index=0,mesh=1,start=null,frame,animation,old=null,progress=1;
 const draw=()=>{
  frame=null;
  const dpr=Math.min(2,window.devicePixelRatio||1);
  const w=Math.round(canvas.clientWidth*dpr),h=Math.round(canvas.clientHeight*dpr);
  if(!w||!h)return;
  if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}
  render(packed[index],w,h,az,el,mesh,dpr,Math.min(w/.37,h/.315),old,progress);
 };
 const redraw=()=>{if(!frame)frame=requestAnimationFrame(draw)};
 canvas.addEventListener('pointerdown',e=>{
  if(!e.isPrimary)return;
  canvas.setPointerCapture(e.pointerId);
  start=[e.clientX,e.clientY,az,el];
 });
 canvas.addEventListener('pointermove',e=>{
  if(!start||!e.isPrimary)return;
  az=start[2]+(e.clientX-start[0])*.011;
  if(e.pointerType==='mouse')el=Math.max(-1.25,Math.min(1.25,start[3]+(e.clientY-start[1])*.008));
  redraw();
 });
 canvas.onlostpointercapture=()=>start=null;
 canvas.onkeydown=e=>{
  if(e.key==='ArrowLeft'||e.key==='ArrowRight'){e.preventDefault();az+=e.key==='ArrowLeft'?-.15:.15;redraw()}
 };
 canvas.parentElement.querySelector('.restore').onclick=()=>{[az,el]=initial;redraw()};
 new ResizeObserver(redraw).observe(canvas);
 draw();
 const show=(i,wire,model,position)=>{
  if(!packed[i]&&model)packed[i]=pack(model,max);
  if(old&&progress<.5)index=packed.indexOf(old);
  old=null;progress=1;
  cancelAnimationFrame(animation);
  const from=mesh,target=wire?0:1,previous=index;
  index=i;
  if(!render.gpu||matchMedia('(prefers-reduced-motion: reduce)').matches||position!==undefined){
   mesh=position??target;redraw();return;
  }
  if(previous!==i&&previous<2&&i<2){old=packed[previous];progress=0}
  if(!old&&mesh===target){redraw();return}
  const begin=performance.now(),duration=old?940:1050;
  const sweep=t=>{
   const f=Math.min(1,Math.max(0,(t-begin)/duration));
   progress=f*f*(3-2*f);
   mesh=from+(target-from)*progress;
   if(f===1)old=null;
   redraw();if(f<1)animation=requestAnimationFrame(sweep);
  };
  animation=requestAnimationFrame(sweep);
 };
 show.turn=angle=>{az=initial[0]+angle;redraw()};
 show.gpu=render.gpu;
 return show;
}
