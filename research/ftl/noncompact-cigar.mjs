// HBE noncompact internal geometry
function run(){
 const c=299792458,ly=9460730472580800,L=4.37*ly;
 const logcosh=x=>x+Math.log1p(Math.exp(-2*x))-Math.log(2);
 const N=(x,a)=>1+a*logcosh(x);
 function simpson(fn,n){let s=fn(0)+fn(1);for(let i=1;i<n;i++)s+=(i%2?4:2)*fn(i/n);return s/(3*n);}
 function route(W,a,u,n){
  const Nt=N(W,a);
  function integrand(s,time){
   if(s===0){const pref=2*W/Math.sqrt(2*a*Math.tanh(W)*W/Nt);return time?pref/Nt:pref*u;}
   const d=W*s*s,w=W-d,delta=a*(d+Math.log1p(Math.exp(-2*w))-Math.log1p(Math.exp(-2*W)));
   const q=delta/Nt,nw=N(w,a),D=Math.sqrt(q*(2-q));
   return 2*W*s/D*(time?1/nw:u*nw/Nt);
  }
  return {W,Nt,distance:2*simpson(s=>integrand(s,false),n),time:2*simpson(s=>integrand(s,true),n),gamma:Nt/Math.sqrt(1-u*u)};
 }
 const profiles=[.1,.5,1,2,2.1,3].map(a=>{
  let min=Infinity;
  for(let i=0;i<=2000;i++){const w=10*i/2000,r= a/N(w,a);min=Math.min(min,2-Math.abs(2*r-2),2-Math.abs(r));}
  return {a,minimumDEC_normalizedBySechSquared:min,passesDEC:min>=-1e-12};
 });
 const routes=[1,10,100,1000,10000].map(W=>{
  const r=route(W,1,.9,65536),r2=route(W,1,.9,131072);
  const R=L/r2.distance;
  return {...r2,apparentSpeed:r2.distance/r2.time,R_for_4_37ly_m:R,depth_ly:W*R/ly,travelDays:R*r2.time/c/86400,launchEnergy1000kg:(r2.gamma-1)*1000*c*c,relativeConvergence:Math.max(Math.abs(r.distance/r2.distance-1),Math.abs(r.time/r2.time-1))};
 });
 const cutoffs=[10,100,1000,10000].map(W=>({W,kineticTimeIntegral:Math.log1p(logcosh(W)),kineticSpaceIntegral:logcosh(W)+logcosh(W)**2/2}));
 const checks={DEC:profiles.every(p=>p.passesDEC===(p.a<=2)),convergence:routes.every(r=>r.relativeConvergence<.0001),superluminal:routes.slice(1).every(r=>r.apparentSpeed>1),timelike:routes.every(r=>r.gamma>=1/Math.sqrt(1-.9**2)),kineticDivergence:cutoffs.every((r,i)=>i===0||r.kineticTimeIntegral>cutoffs[i-1].kineticTimeIntegral&&r.kineticSpaceIntegral>cutoffs[i-1].kineticSpaceIntegral)};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify({checks,routes}));
 return {profiles,routes,cutoffs,checks,scope:"Exact effective Einstein tensor, test massive geodesics; no microphysical source, finite compactification or known matter access."};
}
console.log(JSON.stringify(run(), null, 2));
