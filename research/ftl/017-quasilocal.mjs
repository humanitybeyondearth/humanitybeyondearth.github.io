// 017: spherical linearized Misner-Sharp mass, natural units
const K=0.5197978674891174;
function rho(x,r){const n=Math.sinh(r)**2,m=Math.sinh(r)*Math.cosh(r);
const dt=K*(x*x-3)/(1+x*x)**3,dr=-4*K*x/(1+x*x)**3;
return (n-m)*dt*dt+(n+m)*dr*dr;}
function mass(R,r,N){let sum=0;for(let i=0;i<=N;i++){const y=Math.atan(R)*i/N,x=Math.tan(y);sum+=(i===0||i===N?1:i%2?4:2)*4*Math.PI*x*x*rho(x,r)*(1+x*x);}return sum*Math.atan(R)/(3*N);}
const rows=[];let mesh=0;
for(const r of [.1,.5,1,2]){for(const R of [.1,.3,1,3,10,1000]){const M=mass(R,r,8192);mesh=Math.max(mesh,Math.abs(M-mass(R,r,4096)));rows.push({r,R,M,compactnessCoefficient:2*M/R});}}
const central=2*rho(0,.5);
const checks={central:Math.abs(central+1.537132877403971)<1e-10,mesh:mesh<1e-8,total:rows.filter(x=>x.R===1000).every(x=>Math.abs(x.M-2*Math.sinh(x.r)**2)<1e-8),negativeCore:rows.some(x=>x.M<0)};
const result={central,mesh,checks,rows};if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify(result));console.log(JSON.stringify(result,null,2));