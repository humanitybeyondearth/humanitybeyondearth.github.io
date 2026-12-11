// HBE higher-dimensional constraints
function run(){
 const c=299792458,H0=70*1000/3.085677581491367e22,om=.3,ell=.535*3.085677581491367e22,ly=9.4607304725808e15;
 const q=Math.log(100);
 function torus(m,N){
  let min=Infinity,max=-Infinity,weighted=0,abs=0;
  const h=2*Math.PI/N;
  for(let i=0;i<N;i++)for(let j=0;j<(m===1?1:N);j++){
   const x=i*h,y=j*h;
   // q(w)=log(100)/(2m) sum(1-cos w_i), S=A+3B=0.3 sum sin(w_i)
   const f=q/(2*m)*((1-Math.cos(x))+(m===2?1-Math.cos(y):0));
   const lap=q/(2*m)*(Math.cos(x)+(m===2?Math.cos(y):0));
   const S=.3*(Math.sin(x)+(m===2?Math.sin(y):0));
   const dot=.3*q/(2*m)*(Math.cos(x)*Math.sin(x)+(m===2?Math.cos(y)*Math.sin(y):0));
   const C=lap+dot;
   min=Math.min(min,C);max=Math.max(max,C);weighted+=Math.exp(S)*C;abs+=Math.abs(Math.exp(S)*C);
  }
  return {spacetimeDimensions:4+m,N,minimumNullRicci_R2:min,maximumNullRicci_R2:max,relativeWeightedIntegral:weighted/abs,localCoordinateSpeedRatio:Math.exp(q)};
 }
 // Caldwell-Langlois low-energy flat FRW brane in AdS. Pairwise cosh identity avoids cancellation.
 function brane(z,N){
  const a=ell*H0/c, nodes=[];let norm=0;
  for(let i=0;i<N;i++){
   const x=z*(i+.5)/N;
   const h=Math.sqrt(1+om*x*(3+x*(3+x)));
   // stable h-1 and rapidity difference from rapidity at z=0:
   const dh=om*x*(3+x*(3+x))/(h+1);
   const r=Math.log1p(a*dh*(1+a*(h+1)/(Math.hypot(1,a*h)+Math.hypot(1,a)))/(a+Math.hypot(1,a)));
   const w=1/h;nodes.push([r,w]);norm+=w;
  }
  let s=0;for(let i=0;i<N;i++)for(let j=0;j<i;j++){const [ri,wi]=nodes[i],[rj,wj]=nodes[j];s+=4*wi*wj*Math.sinh((ri-rj)/2)**2;}
  const excessSq=s/norm**2,excess=excessSq/(Math.sqrt(1+excessSq)+1);
  const dist=c/H0*z*norm/N;
  return {z,N,braneDistance_ly:dist/ly,fractionalHorizonGain:excess,lowZApprox:3/32*om**2*a**2*z**2,approxTimeGain_s:excess*dist/c};
 }
 const compact=[torus(1,128),torus(2,128),torus(1,256),torus(2,256)];
 const z=4.37*ly*H0/c;
 const bulk=[brane(z,256),brane(z,512),brane(.01,256),brane(.01,512)];
 const checks={weightedIntegral:compact.every(r=>Math.abs(r.relativeWeightedIntegral)<1e-12),negativeRicci:compact.every(r=>r.minimumNullRicci_R2<0),positiveBulkGain:bulk.every(r=>r.fractionalHorizonGain>0),lowZAgreement:Math.abs(bulk[1].fractionalHorizonGain/bulk[1].lowZApprox-1)<1e-4,bulkConvergence:Math.abs(bulk[1].fractionalHorizonGain/bulk[0].fractionalHorizonGain-1)<1e-4};
 if(Object.values(checks).some(v=>!v))throw Error(JSON.stringify(checks));
 return {compact,bulk,checks,assumptions:{H0_km_s_Mpc:70,Omega_m:om,ell_Mpc:.535,comment:"Illustrative Hubble-flow brane; not actual Alpha Centauri. ell is historical model-specific 68% observational limit, not a confirmed physical size. Horizon gain not measured ship transit speed."}};
}
console.log(JSON.stringify(run(), null, 2));
