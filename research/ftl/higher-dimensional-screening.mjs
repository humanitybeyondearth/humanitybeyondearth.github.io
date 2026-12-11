// HBE FTL extension: higher-dimensional shortcut toy model.
function run(){
 const L=4.37,days=365.25;
 const rows=[0,0.1,1,10,100,1000].map(k=>{
  const d=k===0?L:2*Math.asinh(k*L/2)/k;
  const depth=k===0?0:Math.log(Math.hypot(1,k*L/2))/k;
  const necnorm=-(k*k);
  return {k_per_ly:k,lightTravelDays:d*days,effectiveSpeed_c:L/d,depth_ly:depth,ricciNullContraction_per_ly2:necnorm};
 });
 function simpson(f,a,b,n){const h=(b-a)/n;let sum=f(a)+f(b);for(let i=1;i<n;i++)sum+=(i%2?4:2)*f(a+i*h);return sum*h/3;}
 const k=10,theta=Math.atan2(2,k*L);
 const n1=simpson(t=>1/(k*Math.sin(t)),theta,Math.PI-theta,10000);
 const n2=simpson(t=>1/(k*Math.sin(t)),theta,Math.PI-theta,20000);
 const checks={flat:rows[0].lightTravelDays===L*days,monotone:rows.every((r,i)=>i===0||r.lightTravelDays<rows[i-1].lightTravelDays),geodesicQuadrature:Math.abs(n2-2*Math.asinh(k*L/2)/k)<1e-8,convergence:Math.abs(n2-n1)<1e-8,necViolation:rows.slice(1).every(r=>r.ricciNullContraction_per_ly2<0)};
 if(Object.values(checks).some(v=>!v))throw Error(JSON.stringify(checks));
 return {L_ly:L,rows,checks,quadrature:{n1,n2},scope:"Static 5D product metric with hyperbolic (x,y) sector; test particles assumed free to access bulk; NEC violated in Einstein gravity; no source or ship construction."};
}
console.log(JSON.stringify(run(), null, 2));
