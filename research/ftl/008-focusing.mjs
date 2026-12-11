// HBE 008 radial focusing diagnostics
function run(){
 const pstar=2/Math.sqrt(3)-1, ustar=.5-1/(2*Math.sqrt(3)), vstar=.5-Math.sqrt(3)/2;
 let min=Infinity,best=[],accepted=0;
 for(let i=0;i<=1200;i++)for(let j=0;j<=1200;j++){
  const u=-.5+2*i/1200,v=-.5+2*j/1200,H=3*u+v,nec=H-3*u*u-v*v;
  if(nec>=-1e-14){accepted++;if(u+v<min){min=u+v;best=[u,v];}}
 }
 function intPower(e,L){return Math.abs(e+1)<1e-12?Math.log(L):Math.expm1((e+1)*Math.log(L))/(e+1);}
 const affineCases=[{name:"constant cylinder",u:0,v:0},{name:"flat radial plane",u:0,v:1},{name:"extremal radial-NEC tail",u:ustar,v:vstar},{name:"shrinking circumference",u:.25,v:-.2},{name:"convergent but radial NEC violation",u:-.2,v:-1}].map(r=>({...r,radialNEC_coefficient:3*r.u+r.v-3*r.u*r.u-r.v*r.v,spatialWeightExponent:r.u+r.v,integrals:[10,100,10000,1e8].map(L=>({L,Ix:intPower(r.u+r.v,L)}))}));
 // smooth axis profiles A=a logcosh(s), B=b logcosh(s), F=tanh(s)*cosh(s)^(-d).
 function profile(a,b,d,s){
  const l=s+Math.log1p(Math.exp(-2*s))-Math.log(2),z=Math.tanh(s),S=1/(Math.cosh(s)**2);
  const Ap=a*z, Bp=b*z, Bpp=b*S, fLogP=S/z-d*z;
  const fppOverF=-2*S-2*d*S-d*S+d*d*z*z;
  const radial=-3*(Bpp+Bp*Bp-Ap*Bp)-fppOverF+Ap*fLogP;
  const ext=(a-b)*(S+z*(Ap+3*Bp+fLogP));
  return {radial,ext,Ix:z*Math.exp((a+b-d)*l)};
 }
 const smoothCases=[{name:"flat external, cigar",a:0,b:0,d:0},{name:"localized Lorentz-symmetric warp",a:-1,b:-1,d:0},{name:"time warp with growing spatial scale",a:2,b:1,d:4},{name:"time warp with decreasing spatial scale",a:1,b:-1,d:1}].map(r=>{
  let minRadial=Infinity,minExternal=Infinity;
  for(let i=0;i<2000;i++){const o=profile(r.a,r.b,r.d,.001+i*.01);minRadial=Math.min(minRadial,o.radial);minExternal=Math.min(minExternal,o.ext);}
  return {...r,affineComplete:r.a>=0,finiteIx:r.a+r.b-r.d<0,minRadial,minExternal};
 });
 const old=[10,100,1000,10000].map(W=>{const l=W+Math.log1p(Math.exp(-2*W))-Math.log(2);return {W,Ix:l+l*l/2};});
 const checks={ellipseExtremum:Math.abs(3*ustar+vstar-3*ustar**2-vstar**2)<1e-12&&Math.abs(ustar+vstar+pstar)<1e-12,gridBound:min>=-pstar-1e-12&&min+pstar<.002,affineNEC:affineCases.every(r=>r.radialNEC_coefficient< -1e-12||r.spatialWeightExponent>=-pstar-1e-12),divergentExtremal:affineCases[2].integrals.at(-1).Ix>1e6,convergentCounterexampleViolatesNEC:affineCases.at(-1).radialNEC_coefficient<0,completeSmoothLocalizationViolatesNEC:smoothCases.filter(r=>r.affineComplete&&r.finiteIx).every(r=>r.minRadial<0),reproduce004:Math.abs(old.at(-1).Ix-50003068.07527372)<1e-7};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify({checks,min,smoothCases,affineCases}));
 return {pstar,ustar,vstar,grid:{tested:1201**2,accepted,min,best},affineCases,smoothCases,old,checks,scope:"Analytical radial-null completeness obstruction to finite constant-profile spatial kinetic normalization; grid checks power-law tails only, not general proof or full Einstein-matter simulation."};
}
console.log(JSON.stringify(run(), null, 2));
