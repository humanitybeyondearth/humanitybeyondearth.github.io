// Node 18+, natural units. Vacuum pair sector orthogonal to squeezed packet.
const K=0.5197978674891174, pi=Math.PI;
function calc(s,N){
 const h=12/(s*N), J=w=>w**3/(3*pi*pi), f=w=>K*w**3*Math.exp(-w)/2;
 // vacuum pair kernel H = sqrt(J(x)J(y)) exp(-s²(x+y)²/4).
 // f is |sqrt(J) times packet overlap|; global phase irrelevant.
 let contraction=0, scalar=0, A=0,B=0;
 // A and B via positive frequency integrals, no oscillatory cancellation.
 for(let i=0;i<N;i++){let x=(i+.5)*h, p=0;
 for(let j=0;j<N;j++){let y=(j+.5)*h;
 let e=Math.exp(-s*s*(x+y)**2/4);
 p+=f(y)*e*h;
 A+=f(x)*f(y)*Math.exp(-s*s*(x-y)**2/4)*h*h;
 }
 contraction+=J(x)*p*p*h;scalar+=f(x)*p*h;
 }
 B=scalar;
 const mean=-B*B/(A+Math.sqrt(Math.max(0,A*A-B*B)));
 const vacuum=48/(630*pi**4*s**8);
 const lower=2*(vacuum/2-2*contraction+scalar*scalar);
 return {s,N,A,B,mean,vacuumVariance:vacuum,orthogonalVarianceLower:lower,relativeLower:Math.sqrt(lower)/(-mean),qeiFraction:-mean*16*pi*pi*s**4};
}
const rows=[.1,.3,1,3].map(s=>{let a=calc(s,1200),b=calc(s,2400);return {...b,relativeMesh:Math.abs(a.relativeLower/b.relativeLower-1)}});
if(rows.some(r=>!(r.orthogonalVarianceLower>0&&r.qeiFraction<1&&r.relativeMesh<.01)))throw Error("checks");
console.log(JSON.stringify({central:-9*K*K*(1-Math.exp(-1)),rows},null,2));