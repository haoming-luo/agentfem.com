// Diagram, not a solver. Scale the standard end-loaded cantilever deflection
// curve and keep sections normal to the neutral axis.
export function beamPaths(fraction){
 const points=Array.from({length:49},(_,i)=>i/48);
 function at(u,v){
  const a=Math.atan(fraction*.52*u*(2-u)),h=34*v;
  return [51+480*u-h*Math.sin(a),92+fraction*166*u*u*(3-u)/2+h*Math.cos(a)].map(n=>+n.toFixed(2)).join(',');
 }
 const line=v=>points.map(u=>at(u,v)).join(' ');
 const outline='M'+line(-1)+' L'+points.slice().reverse().map(u=>at(u,1)).join(' ')+'Z';
 const grid=points.slice(1,-1).map(u=>'M'+at(u,-1)+'L'+at(u,1)).join('')+
  [-.75,-.5,-.25,0,.25,.5,.75].map(v=>'M'+line(v)).join('');
 const [x,y]=at(1,-1).split(',').map(Number);
 const arrow='M'+x+','+(y-22-92*fraction)+'V'+(y-11)+'m-10,-12l10,12 10,-12';
 return {outline,grid,arrow};
}
