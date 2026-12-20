const K=0.5197978674891174;
function calc(s,t0,N){let A=0,R=0,I=0;let lo=Math.atan(t0-12*s),hi=Math.atan(t0+12*s),h=(hi-lo)/N;for(let j=0;j<=N;j++){let y=lo+j*h,t=Math.tan(y),q=1+t*t;let re=3*K*(4*t*t*t-4*t)/q**4,im=-3*K*(1-6*t*t+t**4)/q**4;let w=Math.exp(-(((t-t0)/s)**2))/(Math.sqrt(Math.PI)*s)*q*h/3*(j===0||j===N?1:j%2?4:2);A+=w*(re*re+im*im);R+=w*(re*re-im*im);I+=w*2*re*im;}let B=Math.hypot(R,I);if(B>A+1e-12)throw Error("Cauchy");let Q=-B*B/(A+Math.sqrt(Math.max(0,(A-B)*(A+B))));return {s,t0,A,B,Q,ratio:-Q*16*Math.PI**2*s**4};}
let rows=[];for(let s of [.01,.1,.3,1,3,10,30,100])for(let t of [0,.25,1]){let a=calc(s,t,8192),b=calc(s,t,16384);rows.push({...b,error:Math.abs(a.Q-b.Q)*16*Math.PI**2*s**4})}
const result={K,central:-9*K*K*(1-Math.exp(-1)),rows,maxRatio:Math.max(...rows.map(x=>x.ratio)),maxError:Math.max(...rows.map(x=>x.error))};
if(result.maxRatio>1||result.maxError>1e-8||Math.abs(result.central+1.5371328774)>1e-9)throw Error("validation");
console.log(JSON.stringify(result,null,2));
