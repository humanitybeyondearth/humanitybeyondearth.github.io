// HBE 009 wormhole flare and QEI screen
function run(){
 const c=299792458,G=6.67430e-11,hbar=1.054571817e-34,lp=Math.sqrt(hbar*G/c**3),C=4.23,f=.01,ly=9460730472580800,L=4.37*ly;
 function simp(fn,end,n){let sum=fn(0)+fn(end);for(let i=1;i<n;i++)sum+=(i%2?4:2)*fn(end*i/n);return sum*end/(3*n);}
 function scaledLength(e,n){return 2*simp(t=>t===0?2:2*t*Math.exp(t*t)*Math.sqrt(e/(-Math.expm1(-e*t*t))),Math.sqrt(Math.log(2)),n);}
 function scaledAn(e,n){return simp(t=>2*t*Math.exp(-t*t)*Math.sqrt(-Math.expm1(-e*t*t)/e),10,n);}
 const rows=[2,1,.1,.001,1e-6,1e-30,1e-60].map(e=>{
  const sl=scaledLength(e,8192),sa=scaledAn(e,8192);
  return {epsilon:e,throatNEC_Jm3:-e*c**4/(8*Math.PI*G),twoSidedLength_r0:sl/Math.sqrt(e),scaledLength:sl,scaledANECIntegral:sa,ANEC_Jm2:-(c**4)/(2*Math.PI*G)*Math.sqrt(e)*sa,relGridError:Math.max(Math.abs(scaledLength(e,4096)/sl-1),Math.abs(scaledAn(e,4096)/sa-1))};
 });
 const budgets=[.01,1,10,100].map(r=>{
  const maxEps=8*Math.PI*C*lp**2/(f**4*r*r);
  const lengthLower=2*r/Math.sqrt(maxEps*Math.log(2));
  const length=scaledLength(maxEps,8192)*r/Math.sqrt(maxEps);
  return {r0_m:r,epsilonMax:maxEps,minimumLengthLowerBound_m:lengthLower,lengthAtMaxEps_m:length,minimumTimeLowerBound_years:lengthLower/ly,lengthAtMaxEps_ly:length/ly,ratioTo4_37ly:lengthLower/L,NECAtMaxEps_Jm3:-maxEps*c**4/(8*Math.PI*G*r*r)};
 });
 const rMax=Math.sqrt(L*Math.sqrt(8*Math.PI*C)*lp*Math.sqrt(Math.log(2))/(2*f*f));
 const checks={ellisLength:Math.abs(rows[0].twoSidedLength_r0-2*Math.sqrt(3))<1e-10,ellisANEC:Math.abs(rows[0].ANEC_Jm2/(-(c**4)/(8*G))-1)<1e-10,convergence:rows.every(r=>r.relGridError<1e-9),longerForLessViolation:rows.every((r,i)=>!i||r.twoSidedLength_r0>rows[i-1].twoSidedLength_r0),smallEpsLimit:Math.abs(rows.at(-1).scaledANECIntegral-Math.sqrt(Math.PI)/2)<1e-10,bound:budgets.every(r=>r.lengthAtMaxEps_m>=r.minimumLengthLowerBound_m),noReferenceShortcut:budgets.every(r=>r.ratioTo4_37ly>1)};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify({checks,rows,budgets}));
 return {constants:{c,G,hbar,lp,C,f,referenceDistance_ly:4.37},rows,budgets,maxRadiusForNecessaryReferenceTiming_m:rMax,checks,scope:"Ultrastatic two-ended shape family, approximate short-sampling free scalar QEI only. External distance is a hypothetical timing target, no same-universe mouth embedding or physical quantum source."};
}
console.log(JSON.stringify(run(), null, 2));
