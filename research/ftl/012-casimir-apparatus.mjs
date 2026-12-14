function run(){
 const c=299792458,G=6.67430e-11,hbar=1.054571817e-34,sigma=7.6e-7;
 const rows=[1e-6,1e-7,1e-8,1e-9].map(d=>{
 const u=Math.PI**2*hbar*c/(720*d**4),e=u*d,plate=2*sigma*c*c;
 return {d,u,negativeEnergyPerArea:e,pressure:3*u,minimumSupportEnergyPerArea:3*e,plateEnergyPerArea:plate,minimumTotalEnergyPerArea:plate+2*e,normalIntegratedNullStressLower:plate+2*e,plateRatio:plate/e,negativeOnlyCurvature:8*Math.PI*G*u/c**4};
 });
 // Homogenized complete cell: support axial pressure +3u, transverse plate/frame stress -u each, assumed combined DEC.
 // Independently vary auxiliary density and direction; integrated spatial stress cancels.
 let min=Infinity,maxResidual=0,count=0;
 for(let j=0;j<=100;j++){const aux=3+j/10;for(let i=0;i<=1000;i++){const z=i/1000;const vacuum=-4*z*z;const support=aux-1*(1-z*z)+3*z*z;min=Math.min(min,vacuum+support);maxResidual=Math.max(maxResidual,Math.abs(vacuum+support-(aux-1)));count++;}}
 // exterior differential Shapiro delay for a compact positive monopole, endpoints +/- L, b >> source size
 const d=1e-8,A=1,L=100,b=10,e=rows[2].negativeEnergyPerArea*A,plate=rows[2].plateEnergyPerArea*A;
 const factor=4*G/c**5*Math.asinh(L/b);
 const delay={A,L,b,vacuumOnly_s:-factor*e,minimumComplete_s:factor*(plate+2*e),changeFromUnboundPlateBaseline_s:factor*2*e};
 const checks={reproduce003:Math.abs(rows[2].u/43337.53-1)<1e-6,forceDerivative:Math.abs(((Math.PI**2*hbar*c/720)/(d*1.00001)**3-(Math.PI**2*hbar*c/720)/(d*.99999)**3)/(2e-5*d)/(-3*rows[2].u)-1)<1e-8,positiveMass:rows.every(r=>r.minimumTotalEnergyPerArea>0),angularCancellation:maxResidual<1e-12,positiveIntegratedNull:min>=2-1e-12,positiveMonopoleDelay:delay.minimumComplete_s>0};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify(checks));
 return {rows,angularScan:{count,min,maxResidual},delay,checks};
}
console.log(JSON.stringify(run(),null,2));
