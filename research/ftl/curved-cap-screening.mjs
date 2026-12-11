// HBE six-dimensional cap
function run(){
 const c=299792458;
 const profiles=[0,.25,.5,1,1.5,2].map(a=>{
  let minNEC=Infinity,minDEC=Infinity;
  for(let i=0;i<=4096;i++){
   const th=Math.PI*i/8192, N=1+a*(1-Math.cos(th)), rho=1,pX=2*a*Math.cos(th)/N-1,pI=a*Math.cos(th)/N;
   minNEC=Math.min(minNEC,rho+pX,rho+pI);
   minDEC=Math.min(minDEC,rho-Math.abs(pX),rho-Math.abs(pI));
  }
  return {a,maximumCoordinateSpeed_c:1+a,minBulkNEC_kappaR2:minNEC,minBulkDEC_kappaR2:minDEC,shellNEC_kappaR:-2*a/(1+a)};
 });
 function simpson(fn,end,n){if(end===0)return 0;let h=end/n,s=fn(0)+fn(end);for(let i=1;i<n;i++)s+=(i%2?4:2)*fn(i*h);return s*h/3;}
 function path(L,a,grid){
  let best=L,bestTh=0;
  for(let j=1;j<=grid;j++){
   let th=Math.PI*j/(2*grid),N=1+a*(1-Math.cos(th));
   let time=2*simpson(t=>1/(1+a*(1-Math.cos(t))),th,128)+L/N;
   if(time<best){best=time;bestTh=th;}
  }
  return {L_over_R:L,trialTime_c_over_R:best,achievableNullPathSpeed_c:L/best,optimalTrialTheta:bestTh};
 }
 const paths=[1,3,5,10,100,1000].map(L=>path(L,1,512));
 // smooth extension full sphere requires NEC failure near south pole
 const smoothFullSphere=[0,Math.PI/2,Math.PI].map(t=>({theta:t,externalNEC_kappaR2:2*Math.cos(t)/(2-Math.cos(t))}));
 const checks={bulkNEC:profiles.every(p=>p.minBulkNEC_kappaR2>=-1e-12),bulkDECRange:profiles.every(p=>(p.minBulkDEC_kappaR2>=-1e-12)===(p.a<=1)),shellViolation:profiles.slice(1).every(p=>p.shellNEC_kappaR<0),smoothClosureViolation:smoothFullSphere[2].externalNEC_kappaR2<0,trialSpeedBound:paths.every(p=>p.achievableNullPathSpeed_c>=1&&p.achievableNullPathSpeed_c<=2),resolution:Math.abs(path(100,1,1024).trialTime_c_over_R-path(100,1,512).trialTime_c_over_R)<1e-5};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify(checks));
 return {profiles,paths,smoothFullSphere,checks,scope:"Static six-dimensional spherical-cap toy model. Trial paths give upper bounds on minimum null travel time; not geodesic optimization or physical starship. Boundary violates NEC."};
}
console.log(JSON.stringify(run(), null, 2));
