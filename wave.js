// Height-field renderer. Each vertex reads signed FE samples, reconstructed
// using the same antisymmetry as gallery/scatter.js. The chart is oblique.
// Only the display is interpolated: cubic in time, piecewise linear on triangles.
function waveSurface(c,values){
 const gl=c.getContext('webgl2',{alpha:true,antialias:true,premultipliedAlpha:true});
 if(!gl)return null;
 const program=gl.createProgram();
 function shader(kind,source){
  const s=gl.createShader(kind);
  gl.shaderSource(s,'#version 300 es\nprecision highp float;\n'+source);gl.compileShader(s);
  if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));
  gl.attachShader(program,s);
 }
 shader(gl.VERTEX_SHADER,`
 uniform highp sampler2D disp;
 uniform vec4 view;
 uniform vec3 side;
 uniform float time;
 out vec2 grid;
 out float signal;
 out vec3 point;
 float sampleAt(ivec2 p,int n){
  int row=26*n+25-abs(p.y);
  return texelFetch(disp,ivec2(p.x+241*(row%3),row/3),0).r*sign(float(p.y));
 }
 float heightAt(ivec2 p){
  int n=int(time);
  float a=sampleAt(p,n-1),b=sampleAt(p,n),c=sampleAt(p,n+1),d=sampleAt(p,n+2);
  float t=fract(time);
  return b+.5*t*(c-a+t*(2.*a-5.*b+4.*c-d+t*(3.*(b-c)+d-a)));
 }
 void main(){
  int quad=gl_VertexID/6,vertex=gl_VertexID%6;
  ivec2 offset=ivec2((vertex==1||vertex==4||vertex==5)?1:0,(vertex==2||vertex==3||vertex==5)?1:0);
  ivec2 p=ivec2(quad%240,quad/240-24)+offset;
  float h=heightAt(p);
  grid=vec2(p);
  float dx=grid.x-80.;
  float x=view.x+dx*view.z+grid.y*side.x;
  float y=view.y-dx*view.w+grid.y*side.y-h*side.z;
  point=vec3(x,y,grid.y*.009);
  signal=h;
  gl_Position=vec4(x*2.-1.,1.-y*2.,-grid.y/29.,1.);
 }`);
 shader(gl.FRAGMENT_SHADER,`
 in vec2 grid;
 in float signal;
 in vec3 point;
 out vec4 outputColor;
 uniform float pixel;
 void main(){
  vec2 d=max(fwidth(grid),vec2(.0001));
  vec2 dist=abs(fract(grid+.5)-.5)/d;
  float line=1.-smoothstep(.05,.89*pixel,dist.y);
  float crossline=1.-smoothstep(.0,.70*pixel,dist.x);
  float dots=1.-smoothstep(.09,1.05*pixel,length(dist));
  float amplitude=smoothstep(.0,.82,abs(signal));
  float band=smoothstep(-22.,19.,grid.y);
  vec3 base=mix(vec3(.04,.32,.70),vec3(.28,.26,.72),band);
  vec3 peak=signal>0.?vec3(.14,.89,1.):vec3(1.,.46,.26);
  vec3 pigment=mix(base,peak,smoothstep(.02,.66,abs(signal)));
  vec3 n=normalize(cross(dFdx(point),dFdy(point)));
  float rim=pow(1.-abs(n.z),3.);
  float light=pow(abs(dot(n,normalize(vec3(.15,.76,.63)))),5.);
  float wire=.9*line+.34*crossline+.44*dots;
  float beam=smoothstep(.43,.98,abs(signal));
  vec3 glow=pigment*(.13+.4*amplitude+.73*light+.28*rim+wire*(.61+.52*amplitude));
  glow+=vec3(.54,.74,.91)*(.23*light+beam*(.53+.68*wire)+dots*.16);
  float alpha=mix(.54,.99,smoothstep(.0,.32,abs(signal)));
  // Fade along the actual mesh, even when its silhouette bends.
  float fade=1.-smoothstep(10.,23.85,abs(grid.y));
  float coverage=min(1.,alpha+.27*wire)*fade;
  outputColor=vec4((glow+vec3(.003,.012,.03))*coverage,coverage);
 }`);
 gl.linkProgram(program);
 if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
 gl.useProgram(program);
 const texture=gl.createTexture();
 gl.bindTexture(gl.TEXTURE_2D,texture);
 gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
 gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
 function upload(samples){
  gl.bindTexture(gl.TEXTURE_2D,texture);
  gl.texImage2D(gl.TEXTURE_2D,0,gl.R32F,723,samples.length/723,0,gl.RED,gl.FLOAT,Float32Array.from(samples,v=>v/1550));
 }
 upload(values);
 // Quads arrive back to front; translucent foreground must not erase a fold behind it.
 gl.disable(gl.DEPTH_TEST);gl.enable(gl.BLEND);
 gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
 const slot=name=>gl.getUniformLocation(program,name);
 const view=slot('view'),side=slot('side'),time=slot('time'),pixel=slot('pixel');
 const paint=(frame,w,h,d,small)=>{
  gl.viewport(0,0,c.width,c.height);
  gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  gl.uniform4f(view,small?.48:.73,small?.51:.547,small?.0105:.00625,small?.0018:.0030);
  gl.uniform3f(side,small?.008:.0040,.0073,small?.266:.213);
  gl.uniform1f(time,frame);gl.uniform1f(pixel,d);
  gl.drawArrays(gl.TRIANGLES,0,240*48*6);
 };
 paint.upload=upload;
 return paint;
}
// Horizontal positions follow the sampled plate. Height is a plot of u_y,
// NOT an out-of-plane mode. Signed transverse displacements are in 0.0001 pm.
export function wave(get,mini=false){
 return start();
 async function start(){
  const surface=document.querySelector(mini?'#scatter':'#pulse'),button=document.querySelector(mini?'#atlasPlay':'#runWave');
  let c=surface.querySelector('canvas');
  const stride=26*241;
  function decode(bytes,count){
   const samples=new Int16Array(bytes);
   if(samples.length!==count*stride)throw Error('Wave archive size');
   for(let i=0;i<samples.length;i++)if(i%241)samples[i]+=samples[i-1];
   return samples;
  }
  const seed=decode(Uint8Array.from(atob(document.querySelector('#pulse canvas').dataset.preview||c.dataset.preview),s=>s.charCodeAt(0)).buffer,1);
  // Cubic sampling needs four neighbours; the texture packs three rows per line.
  let data=new Int16Array(6*stride);
  for(let offset=0;offset<data.length;offset+=stride)data.set(seed,offset);
  let gpu,ctx,backdrop,ink;
  let w,h,d,small,frame=1;
  const reduced=matchMedia('(prefers-reduced-motion: reduce)');
  function software(){
   gpu=null;
   const preview=c.dataset.preview;
   c=document.createElement('canvas');if(preview)c.dataset.preview=preview;
   surface.replaceChildren(c);
   ctx=c.getContext('2d',{alpha:true});
   backdrop=document.createElement('canvas');
   ink=backdrop.getContext('2d');
   resize();
  }
  const upper=new Float32Array(241),lower=new Float32Array(241);
  function draw(){
   if(!w||!h)return;
   const n=Math.floor(frame);
   if(gpu){gpu(frame,w,h,d,small);return}
   const origin=small?.48:.73;
   const base=h*(small?.51:.547);
   const sx=w*(small?.0105:.00625),sy=h*(small?.0018:.0030);
   const side=w*(small?.008:.004),dy=h*.0073;
   const amp=h*(small?.266:.213)/1550;
   const start=n*stride;
   ink.clearRect(0,0,w,h);
   // A diagonal gradient follows the same baseline as the projection.
   const slope=sy/sx,span=h*.38/(1+slope*slope);
   const cx=origin*w;
   const stroke=ink.createLinearGradient(cx-span*slope,base-span,cx+span*slope,base+span);
   stroke.addColorStop(0,'#e4ffff');stroke.addColorStop(.24,'#6df7ff');
   stroke.addColorStop(.45,'#519cff');stroke.addColorStop(.60,'#8179ff');stroke.addColorStop(.81,'#ff9e80');stroke.addColorStop(1,'#ffd3ae');
   const fill=ink.createLinearGradient(0,h*.24,0,h*.88);
   fill.addColorStop(0,'#064997');fill.addColorStop(.54,'#061e52');fill.addColorStop(1,'#0a0c23');
   const step=1;
   const x0=origin*w-80*sx;
   const read=idx=>data[idx]+(data[idx+stride]-data[idx])*(frame-n);
   for(let j=-24;j<=24;j+=step){
    const a=Math.abs(j),lo=Math.floor(a),f=a-lo,sign=j<0?-1:1;
    const k=Math.min(1,(24-a)/14),fade=k*k*(3-2*k);
    const addr=start+(25-lo)*241;
    const ox=x0+j*side,oy=base+j*dy+80*sy;
    const line=new Path2D();
    for(let i=0;i<241;i++){
     const u=(read(addr+i)*(1-f)+read(addr-241+i)*f)*sign;
     const x=ox+i*sx,y=oy-i*sy-u*amp;
     upper[i]=y;
     if(!i)line.moveTo(x,y);else line.lineTo(x,y);
    }
    if(j>-24){
     const strip=new Path2D(line);
     for(let i=240;i>=0;i--)strip.lineTo(ox+i*sx-side*step,lower[i]);
     strip.closePath();ink.fillStyle=fill;ink.globalAlpha=.92*fade;ink.fill(strip);
     ink.beginPath();
     for(let i=0;i<=240;i++){
      ink.moveTo(ox+i*sx-side*step,lower[i]);ink.lineTo(ox+i*sx,upper[i]);
     }
     ink.lineWidth=.75;ink.strokeStyle=stroke;ink.globalAlpha=.55*fade;ink.stroke();
    }
    ink.globalAlpha=.88*fade;ink.lineWidth=1.05;ink.strokeStyle=stroke;ink.stroke(line);
    lower.set(upper);
   }
   ctx.clearRect(0,0,c.width,c.height);
   ctx.globalCompositeOperation='source-over';
   ctx.drawImage(backdrop,0,0);

  }
  function resize(){
   d=Math.min(gpu?1.5:1,devicePixelRatio||1);
   w=c.clientWidth;h=c.clientHeight;
   small=getComputedStyle(c).getPropertyValue('--portrait').trim()==='1';
   const cw=Math.round(w*d),ch=Math.round(h*d);
   if(c.width!==cw||c.height!==ch){
    c.width=cw;c.height=ch;
   }
   if(backdrop&&(backdrop.width!==cw||backdrop.height!==ch)){
    backdrop.width=cw;backdrop.height=ch;ink.setTransform(d,0,0,d,0,0);
   }
   draw();
  }
  try{gpu=waveSurface(c,data)}catch(err){console.warn('Wave renderer:',err)}
  if(!gpu)software();
  else c.addEventListener('webglcontextlost',software,{once:true});
  new ResizeObserver(resize).observe(surface);
  if(!mini)button.closest('.waveControls').hidden=false;
  try{
   const res=await get('carrier.gz');
   const bytes=new Uint8Array(await res.arrayBuffer());
   const raw=bytes[0]===31?await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer():bytes.buffer;
   const loop=decode(raw,45);
   if(!seed.every((v,i)=>v===loop[stride+i]))throw Error('Wave opening frame mismatch');
   gpu?.upload(loop);
   data=loop;
  }catch(err){
   if(!mini)document.querySelector('#waveStill').hidden=false;
   console.warn('Static wave:',err);
   return;
  }
  if(mini){
   const drawSample=t=>{frame=1+42*(t%1);draw()};
   return drawSample;
  }
  autoWave(surface,v=>{frame=v;draw()},reduced,button);
  button.hidden=false;
 }
}

// Browsing never controls the carrier phase. Advance monotonically; the
// matched guard frames let the GPU cross the seam without a turnaround.
function autoWave(canvas, paint, reduced, button) {
 let visible=false,paused=reduced.matches,raf=0,last=0,elapsed=0;
 const film=document.querySelector('#film');
 const playable=()=>visible && !paused && !document.hidden && !film?.open && canvas.style.opacity!=='0';
 function tick(now) {
  raf=0;
  if(!playable())return;
  elapsed=(elapsed+Math.min(50,Math.max(0,now-last)))%11200;
  last=now;
  // The Answer to Life, the Universe, and Everything.
  paint(1+42*elapsed/11200);
  raf=requestAnimationFrame(tick);
 }
 function sync(){
  button.dataset.paused=String(paused);
  if(!playable()){cancelAnimationFrame(raf);raf=0}
  else if(!raf){last=performance.now();raf=requestAnimationFrame(tick)}
 }
 button.onclick=()=>{paused=!paused;sync()};
 reduced.addEventListener('change',()=>{paused=reduced.matches;sync()});
 document.addEventListener('visibilitychange',sync);
 // The scroll handoff can fade the canvas out before its box leaves the screen.
 new MutationObserver(()=>{
  if(playable()!==Boolean(raf))sync();
 }).observe(canvas,{attributes:true,attributeFilter:['style']});
 film?.addEventListener('close',sync);
 new IntersectionObserver(([entry])=>{visible=entry.isIntersecting;sync()}).observe(canvas);
 sync();
}
