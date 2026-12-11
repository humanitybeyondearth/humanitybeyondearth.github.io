// Optimize launch energy within fixed geometry
function run(){
 const c=299792458,L=4.37*9460730472580800,m=1000;
 const ratio=x=>x/Math.asinh(x);
 function root(s){let a=1e-8,b=1;while(ratio(b)<s)b*=2;for(let i=0;i<100;i++){const x=(a+b)/2;if(ratio(x)<s)a=x;else b=x;}return (a+b)/2;}
 const rows=[2,10,100,1000].map(s=>{
 const x=root(s),R=L/(2*x),u=Math.sqrt(x/(Math.hypot(1,x)+x));
 const gamma=(Math.hypot(1,x)+x),energy=(gamma-1)*m*c*c;
 const f=v=>Math.hypot(1,x/v)/Math.sqrt(1-v*v);
 let scanMin=Infinity;for(let i=1;i<10000;i++)scanMin=Math.min(scanMin,f(i/10000));
 return {nullTarget:s,optimalU:u,minGamma:gamma,scanMinGamma:scanMin,energy_J:energy,DT_equivalent_kg:energy/3.4e14,travelDays:2*R*Math.asinh(x/u)/c/86400,apparentSpeed_c:x/Math.asinh(x/u),analyticError:Math.abs(f(u)/gamma-1)};
 });
 const checks={analytic:rows.every(r=>r.analyticError<1e-12),grid:rows.every(r=>r.scanMinGamma>=r.minGamma*(1-1e-12)&&r.scanMinGamma/r.minGamma<1.000001)};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify(checks));
 return {rows,checks,scope:"Fixed accelerated-brane background, no source or access solution; minimum launch energy only within straight geodesic family at fixed R and L; ignores infrastructure and braking."};
}
console.log(JSON.stringify(run(), null, 2));
