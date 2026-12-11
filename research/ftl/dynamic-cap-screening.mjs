// HBE fixed-lapse dynamical compactification bound
function run(){
 const rows=[];
 for(const a of [.1,.25,.5,1,2])for(const delta of [.01,.1,.5]){
  const lifetime=Math.sqrt(16*delta*(1+delta)/(a*(1+2*a)));
  const maxDistance=(1+2*a)*lifetime;
  rows.push({a,delta,maxLifetime_c_over_R0:lifetime,maxReachableDistance_over_R0:maxDistance,minimumTransitTime100_c_over_R0:100/(1+2*a),possible100:maxDistance>=100});
 }
 // ODE for maximum permitted radius evolution at south pole with zero initial derivative:
 function evolve(a,h){
  let r=1,v=0,t=0; const f=(r,v)=>[v,-a*(1+2*a)/r];
  while(r>.9&&t<10){
   const [k1,l1]=f(r,v),[k2,l2]=f(r+h*k1/2,v+h*l1/2),[k3,l3]=f(r+h*k2/2,v+h*l2/2),[k4,l4]=f(r+h*k3,v+h*l3);
   r+=h*(k1+2*k2+2*k3+k4)/6;v+=h*(l1+2*l2+2*l3+l4)/6;t+=h;
  }
  return {a,h,t,r,v,energyError:Math.abs(v*v/2+a*(1+2*a)*Math.log(r))};
 }
 const samples=[evolve(1,.0001),evolve(1,.00005)];
 const checks={all100Excluded:rows.every(r=>!r.possible100),energyIntegral:samples.every(r=>r.energyError<1e-10),convergence:Math.abs(samples[0].t-samples[1].t)<=.00011};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify(checks));
 return {rows,samples,checks,scope:"Necessary south-pole NEC only; no full dynamical Einstein solution. Bound applies to fixed lapse, static external metric and bounded homogeneous internal radius."};
}
console.log(JSON.stringify(run(), null, 2));
