// DENIM | signal flow schematic. No inference, no synthetic activations.
// The two traces share the saved step axis. x: percent, y: MPa.
// Give the canvas its own CSS width AND height; the caller owns all scheduling.
export function neural(canvas) {
  const g=canvas.getContext('2d');
  if(!g)return function draw(){};
  const tau=2*Math.PI,cyan='#86eaff',copper='#ffb57e',ice='#eff7ff';
  let cache=null, last='';
  function disc(a,b,r,c) {
    g.beginPath();g.arc(a,b,r,0,tau);g.fillStyle=c;g.fill();
  }
  function line(path,color,size) {
    g.strokeStyle=color;g.lineWidth=size;g.stroke(path);
  }
  function glow(a,b,r,c) {
    const grad=g.createRadialGradient(a,b,0,a,b,r);
    grad.addColorStop(0,c+'57');grad.addColorStop(.4,c+'20');grad.addColorStop(1,c+'00');
    g.fillStyle=grad;g.fillRect(a-r,b-r,r*2,r*2);
  }
  function gradient(a,b,palette){
    const paint=g.createLinearGradient(a,0,b,0);
    palette.forEach((c,i)=>paint.addColorStop(i/(palette.length-1),c));
    return paint;
  }
  function label(t,a,b,w,size,c,weight=500){
    g.font=weight+' '+size+'px -apple-system,BlinkMacSystemFont,"Segoe UI","PingFang SC",sans-serif';
    g.fillStyle=c;g.fillText(t,a,b,w);
  }
  function trace(data,count,left,right,cy,amp){
    const pts=[],outline=new Path2D();
    let max=0;
    for(let i=0;i<count;i++)max=Math.max(max,Math.abs(data[i]));
    for(let i=0;i<count;i++){
      const p=[left+(right-left)*i/Math.max(1,count-1),cy-amp*data[i]/(max||1)];
      pts.push(p);outline.lineTo(...p);
    }
    return {pts,outline,left,right};
  }
  function make(x,y,count,w,h){
    const cx=w/2,cy=h*.53,span=Math.min(w*.145,h*.51),amp=h*.202;
    const banks=[],wires=new Path2D();
    // Stylised connections, not DENIM's layer widths. Feedback represents
    // the constitutive state carried into the next increment, not an RNN.
    for(let j=0;j<4;j++){
      const inner=j===1||j===2,m=inner?5:3,bank=[];
      for(let i=0;i<m;i++){
        const px=cx+span*(2*j/3-1);
        const py=cy+amp*(inner?1:.64)*(2*i/(m-1)-1);
        bank.push([px,py]);
        if(j)for(const [a,b] of banks[j-1]){
          const u=(px-a)*.42;
          wires.moveTo(a,b);wires.bezierCurveTo(a+u,b,px-u,py,px,py);
        }
      }
      banks.push(bank);
    }
    const left=trace(x,count,w*.023,w*.236,cy,amp);
    const right=trace(y,count,w*.764,w*.977,cy,amp);
    const inputs=new Path2D(),outputs=new Path2D();
    for(const [a,b] of banks[0]){
      const start=left.right+5;
      inputs.moveTo(start,cy);inputs.bezierCurveTo((a+start)/2,cy,(a+start)/2,b,a,b);
      outputs.moveTo(w-a,b);outputs.bezierCurveTo(w-(a+start)/2,b,w-(a+start)/2,cy,w-start,cy);
    }
    const loop=new Path2D(),top=h*.232,joint=cy-amp*.64;
    loop.moveTo(cx+span,joint);
    loop.bezierCurveTo(cx+span,top,cx+span*.83,top,cx+span*.45,top);
    loop.lineTo(cx-span*.45,top);
    loop.bezierCurveTo(cx-span*.83,top,cx-span,top,cx-span,joint);
    const arrow=new Path2D(),s=Math.min(4.4,w*.011);
    arrow.moveTo(cx+s,top-s*.7);arrow.lineTo(cx-s*.3,top);arrow.lineTo(cx+s,top+s*.7);
    return {x,y,w,h,count,cx,cy,span,banks,wires,inputs,outputs,loop,top,arrow,left,right};
  }
  return function draw({step=0,x,y,pair=[],zh=true,time=0,reduced=false}={}){
    const w=canvas.clientWidth,h=canvas.clientHeight;
    if(!w||!h)return;
    const d=Math.min(2.5,window.devicePixelRatio||1),W=Math.round(w*d),H=Math.round(h*d);
    const resized=canvas.width!==W||canvas.height!==H;
    if(resized){canvas.width=W;canvas.height=H}
    const n=Math.min(x?.length||0,y?.length||0);
    if(!n){g.clearRect(0,0,W,H);last='';return}
    const k=Math.max(0,Math.min(n-1,Math.round(step)||0));
    const tick=reduced?0:Math.floor(time*0.03);
    const key=[k,zh,reduced,tick,pair[0],pair[1]].join('/');
    if(!cache||cache.w!==w||cache.h!==h||cache.x!==x||cache.y!==y||cache.count!==n)
      cache=make(x,y,n,w,h);
    else if(!resized&&last===key)return;
    last=key;
    const {banks,span,cy,cx,wires,inputs,outputs,loop,top,arrow,left,right}=cache;
    const a=Math.min(1.15,w/510,h/160),r=Math.max(2.25,3.4*a);
    const fs=Math.max(11,Math.min(14,Math.round(w/35),Math.round(h*.097)));
    const other=pair[0]===k?pair[1]:pair[1]===k?pair[0]:-1;
    g.save();g.setTransform(W/w,0,0,H/h,0,0);g.clearRect(0,0,w,h);
    g.textAlign='center';g.textBaseline='middle';g.lineJoin='round';g.lineCap='round';
    function plot({pts,outline,left:L,right:R},tone,dark){
      const path=new Path2D();
      for(let i=0;i<=k;i++)path.lineTo(...pts[i]);
      line(outline,'#5d728d',1.12);
      line(path,gradient(L,R,[dark,tone]),Math.max(1.55,2.1*a));
      const [u,v]=pts[k];
      if(pts[other]){
        const [j,l]=pts[other];
        disc(j,l,r+1,'#bdd1e8');disc(j,l,r-.4,'#0b1726');
      }
      glow(u,v,3.5*r,tone);disc(u,v,r+1.6,'#0a1624');disc(u,v,r+.35,tone);disc(u,v,r*.43,ice);
    }
    plot(left,cyan,'#398cff');plot(right,copper,'#ee8458');
    const beam=gradient(left.right,right.left,[cyan,'#55c6ff','#a0acff','#ffd1a5',copper]);
    g.globalAlpha=.37;line(wires,beam,.94);g.globalAlpha=.64;
    line(inputs,beam,1.05);line(outputs,beam,1.05);line(loop,copper,1.22);
    g.globalAlpha=1;line(arrow,'#ffcfaa',1.65);
    if(!reduced){
      const phase=(tick%108)/108;
      const u=w*(.11+.78*phase),rad=w*.12;
      const sweep=gradient(u-rad,u+rad,['#bcefff00','#dcfaff48','#efffffdb','#d9ffff00']);
      line(inputs,sweep,1.65);line(wires,sweep,1.26);line(outputs,sweep,1.65);
      const v=cx+span*(1.6-3.2*phase);
      line(loop,gradient(v-span*.55,v+span*.55,['#ffbe8000','#ffedd1','#ffbd8500']),1.9);
    }
    for(let j=0;j<banks.length;j++)for(const [u,v] of banks[j]){
      const tone=[cyan,'#9fceff','#c6c4ff',copper][j];
      glow(u,v,3.45*r,tone);disc(u,v,r+1.15,'#0a1729');disc(u,v,r,tone);disc(u-.2*r,v-.25*r,.5*r,ice);
    }
    const y1=Math.round(h*.091),y2=Math.round(h*.899),pad=w*.257;
    label(zh?'加载路径':'Strain path',w*.13,y1,pad,fs,'#c9d8e7');
    label(zh?'状态记忆':'State memory',cx,y1,w*.4,fs,'#f4c39d');
    label(zh?'预测应力':'Stress',w*.87,y1,pad,fs,'#c9d8e7');
    label(x[k].toFixed(3)+'%',w*.13,y2,pad,fs+1,cyan,550);
    label(zh?'DENIM · 示意':'DENIM · schematic',cx,y2,w*.42,fs,'#b7c9dd');
    const sign=y[k]<-.05?'−':y[k]>=.05?'+':'';
    label(sign+Math.abs(y[k]).toFixed(1)+' MPa',w*.87,y2,pad,fs+1,copper,550);
    g.restore();
  };
}
