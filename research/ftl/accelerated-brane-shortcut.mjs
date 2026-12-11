// HBE exact lapse-only toy model
function run(){
 const c=299792458, ly=9460730472580800,L=4.37*ly,m=1000;
 const ratio=x=>x/Math.asinh(x);
 function root(s){let a=1e-8,b=1;while(ratio(b)<s)b*=2;for(let i=0;i<100;i++){let x=(a+b)/2;if(ratio(x)<s)a=x;else b=x;}return (a+b)/2;}
 const rows=[2,10,100,1000].map(s=>{
 const x=root(s),R=L/(2*x),u=.9,alpha=Math.asinh(x/u),gamma=1/Math.sqrt(1-u*u),launchGamma=gamma*Math.cosh(alpha);
 const t=2*R*alpha/c,depth=R*(Math.cosh(alpha)-1);
 // transformed straight Minkowski trajectory. tau=-alpha .. alpha, X constant, x=u*T.
 let maxNormErr=0,maxEndpointErr=0;
 for(let j=0;j<=1000;j++){
  const a=-alpha+2*alpha*j/1000,X=R*Math.cosh(alpha);
  const w=X/Math.cosh(a)-R;
  const dxda=u*X/(Math.cosh(a)**2);
  const dwda=-X*Math.tanh(a)/Math.cosh(a);
  const Ndct=X/Math.cosh(a);
  const v2=(dxda/Ndct)**2+(dwda/Ndct)**2;
  const expected=1-(1-u*u)/(Math.cosh(a)**2);
  maxNormErr=Math.max(maxNormErr,Math.abs(v2-expected));
  if(j===0||j===1000)maxEndpointErr=Math.max(maxEndpointErr,Math.abs(w/R));
 }
 return {targetNullSpeed_c:s,R_m:R,braneProperAcceleration_m_s2:c*c/R,braneAcceleration_g:c*c/R/9.80665,massiveSpeed_c:L/(c*t),massiveTravelDays:t/86400,bulkInertialSpeed_c:u,maximumDepth_ly:depth/ly,launchGamma,launchKineticEnergy_J:(launchGamma-1)*m*c*c,maxNormErr,maxEndpointErr};
 });
 // smooth lapse, dimensionless w/R, epsilon/R. G_tt=G_ww=0, G_ii=N''/N. NEC, WEC but DEC fails.
 const smooth=[.1,.01,.001].map(e=>{
 let min=Infinity,max=0,integral=0; const n=20000,range=20*e,h=2*range/n;
 for(let j=0;j<=n;j++){
 const w=-range+j*h,N=1+Math.hypot(w,e)-e,d2=e*e/Math.hypot(w,e)**3,p=d2/N;
 min=Math.min(min,p);max=Math.max(max,p);integral+=(j===0||j===n?1:j%2?4:2)*d2;
 }
 return {epsilonOverR:e,minPressure_kappaR2:min,maxPressure_kappaR2:max,integralLapseSecondDerivative:integral*h/3,energyDensity:0,NEC:true,DEC:false};
 });
 const checks={nullTarget:rows.every(r=>Math.abs(ratio(L/(2*r.R_m))/r.targetNullSpeed_c-1)<1e-12),massiveSlowerThanNull:rows.every(r=>r.massiveSpeed_c<r.targetNullSpeed_c),timelikeNorm:rows.every(r=>r.maxNormErr<1e-12),returnToBrane:rows.every(r=>r.maxEndpointErr<1e-12),positivePressure:smooth.every(r=>r.minPressure_kappaR2>0),thinWallJump:smooth.every(r=>Math.abs(r.integralLapseSecondDerivative-2*20/Math.hypot(20,1))<1e-10)};
 if(Object.values(checks).some(v=>!v))throw Error(JSON.stringify(checks));
 return {L_ly:4.37,vehicleMass_kg:m,rows,smooth,checks,scope:"Fixed Rindler-type background, inertial bulk geodesics with artificial brane coupling assumed. Brane observers uniformly accelerated; no demonstrated ordinary inertial endpoints, gravity localization, or controllable physical source. Launch energy is local test-body kinetic energy only; not total infrastructure energy."};
}
console.log(JSON.stringify(run(), null, 2));
