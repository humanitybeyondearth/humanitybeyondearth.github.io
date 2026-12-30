// 018: initial-slice lapse and radial optical coefficient, not arrival time.
const K=0.5197978674891174;
function sim(f,a,b,N){let s=0;for(let i=0;i<=N;i++)s+=(i===0||i===N?1:i%2?4:2)*f(a+(b-a)*i/N);return s*(b-a)/(3*N)}
function rho(x,r){let n=Math.sinh(r)**2,m=Math.sinh(r)*Math.cosh(r);return K*K*((n-m)*(x*x-3)**2+(n+m)*16*x*x)/(1+x*x)**6}
function mass(x,r,N){return sim(y=>4*Math.PI*Math.tan(y)**2*rho(Math.tan(y),r)/Math.cos(y)**2,0,Math.atan(x),N)}
// p_r=rho for minimally coupled spherical massless scalar.
// integration by parts: Phi/eps=-M/x-8pi integral_x^infty y rho dy.
function row(x,r,N){let M=mass(x,r,N),I=sim(y=>Math.tan(y)*rho(Math.tan(y),r)/Math.cos(y)**2,Math.atan(x),Math.PI/2,N);let phi=-M/x-8*Math.PI*I;return {x,r,M,phi,optical:phi-M/x}}
const rows=[];let error=0;for(let r of [.1,.5,1,2])for(let x of [.1,.3,1,3,10]){let a=row(x,r,8192),b=row(x,r,4096);error=Math.max(error,Math.abs(a.optical-b.optical));rows.push(a)}
const checks={prior:Math.abs(mass(.3,.5,8192)+.04621876087481513)<1e-10,total:Math.abs(mass(1000,.5,8192)-2*Math.sinh(.5)**2)<1e-8,convergence:error<1e-8};
if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify(checks));
console.log(JSON.stringify({checks,error,rows},null,2));