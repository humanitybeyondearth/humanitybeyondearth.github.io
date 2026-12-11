// HBE FTL-003: optimistic material screening, not an engineering design.
function run() {
 const c=299792458,G=6.67430e-11,hbar=1.054571817e-34,mu0=1.25663706212e-6,sigma=7.6e-7,E=1.9370492498005612e43;
 const casimir=[1e-6,1e-7,1e-8,1e-9,1e-10].map(d=>{
  const density=-(Math.PI**2*hbar*c)/(720*d**4);
  const energyArea=density*d,platesArea=2*sigma*c*c;
  return {d,density,energyArea,platesArea,plateToVacuumRatio:platesArea/Math.abs(energyArea),areaRequired:E/Math.abs(energyArea),plateMass:2*sigma*E/Math.abs(energyArea)};
 });
 const magnets=[10,100,1000].map(B=>({B,density:B*B/(2*mu0),curvatureScale:8*Math.PI*G/c**4*B*B/(2*mu0)}));
 const supply=[{source:"DT fusion",Jkg:3.4e14},{source:"perfect total mass conversion",Jkg:c*c}].map(s=>({...s,kg:E/s.Jkg}));
 const wormhole=[0.01,1,10].map(r=>({r,radialNEC:-(c**4)/(8*Math.PI*G*r*r)}));
 const checks={casimirScaling:Math.abs(casimir[2].density/casimir[1].density-1e4)<1e-6,allPlateRatiosAboveOne:casimir.every(x=>x.plateToVacuumRatio>1),magneticPositive:magnets.every(x=>x.density>0),wormholeNECNegative:wormhole.every(x=>x.radialNEC<0)};
 if(Object.values(checks).some(v=>!v))throw Error(JSON.stringify(checks));
 return {casimir,magnets,supply,wormhole,checks,notes:"Ideal perfect-conductor Casimir extrapolation; graphene is only an optimistic mass proxy, not a perfect conductor. Ignores supports, no physical source matched to warp stress tensor. Wormhole assumes static Morris-Thorne throat b'=0, finite redshift. Positive energy equivalences are not a fuel budget."};
}
console.log(JSON.stringify(run(), null, 2));
