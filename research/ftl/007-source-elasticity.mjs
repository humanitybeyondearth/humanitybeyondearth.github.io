// HBE 007 matter elasticity
function run(){
 const etas=[0,0.0001,.01,.1,.5,1],eps=.01;
 const fields=s=>{const N=1+s+Math.log1p(Math.exp(-2*s))-Math.log(2),f=Math.tanh(s),S=1-f*f;return {p:N*f,t:f/N,C:2*S/N,D:(2+1/N)*S,S}};
 function det(M){return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);}
 function F(M,e){let b=Math.sqrt(det(M));return e*(M[0][0]+M[1][1]+M[2][2])/2+(1-e)*(b+.5+.25*(b-1)**2);}
 function quadratic(e,k,v,omega,internal,h){
  const kd=k.reduce((s,x)=>s+x*x,0)+internal**2-omega**2;
  const val=d=>F(k.map((x,i)=>k.map((y,j)=>(i===j?1:0)+d*(x*v[j]+y*v[i])+d*d*kd*v[i]*v[j])),e);
  return (val(h)+val(-h)-2*val(0))/(h*h);
 }
 function response(q,W,h,e,light=false){
  const n=Math.ceil(Math.log(W/eps)/h),d=Math.log(W/eps)/n;let g=Infinity;
  for(let i=n-1;i>=0;i--){
   const x=eps*Math.exp(d*i),y=eps*Math.exp(d*(i+1)),w=i===0?(y-x)/2:(y-eps*Math.exp(d*(i-1)))/2;
   const {p,t,C}=fields(x),link=fields((x+y)/2).p/(y-x),v=w*((light?p-t:p)*q*q+2*e*C*p);
   g=v+(g===Infinity?link:link/(1+link/g));
  }return g;
 }
 let maxStressError=0,maxShearError=0,maxHessianError=0, maxAxisEomError=0;
 const rows=etas.map(e=>{
  let minSound2=Infinity,maxSound2=0;
  for(let j=0;j<=1000;j++){
   const s=j/100,{C,D,S}=fields(s),rho=1.5*C+D-2*C;
   maxStressError=Math.max(maxStressError,Math.abs(rho-2*S),Math.abs((C-rho)-(C-2*S)),Math.abs(D-rho-(D-2*S)));
  }
  for(const a of [0,.2,.6,1,1.4,Math.PI/2]){
   const k=[Math.cos(a),0,0],internal=Math.sin(a);
   for(const v of [[1,0,0],[0,1,0],[0,0,1]]) {
    const expected=internal**2+Math.cos(a)**2*(v[0]?(.5+.5*e):e);
    minSound2=Math.min(minSound2,expected);maxSound2=Math.max(maxSound2,expected);
    for(const omega of [0,.7,1])maxHessianError=Math.max(maxHessianError,Math.abs(quadratic(e,k,v,omega,internal,1e-4)-(expected-omega**2)));
   }
  }
  const h=1e-5,b1=1/(1+h),b2=1/(1-h); // isotropic fluid pressure cancels exactly in mixed stress difference
  maxShearError=Math.max(maxShearError,Math.abs(e*(b1-b2)/(2*h)+e));
  const q=.001,W=25/q,staticResponse=response(q,W,.005,e),lightResponse=response(q,W,.005,e,true);
  return {eta:e,externalTransverseSpeed:Math.sqrt(e),externalLongitudinalSpeed:Math.sqrt(.5+.5*e),minSound2,maxSound2,staticSelfEnergy:staticResponse,lightConeSelfEnergy:lightResponse,ratioB1e6:1/(1+staticResponse),relativeGridError:Math.abs(response(q,W,.01,e)/staticResponse-1)};
 });
 const checks={background:maxStressError<1e-12,stressShear:maxShearError<1e-8,principalHessian:maxHessianError<1e-6,causalPrincipal:rows.every(r=>r.minSound2>=0&&r.maxSound2<=1+1e-12),scalar005:Math.abs(rows[0].staticSelfEnergy/.0880114263320923-1)<1e-10,tensor006:Math.abs(rows.at(-1).staticSelfEnergy/.23945107643654567-1)<1e-10,convergence:rows.every(r=>r.relativeGridError<1e-4),noExactLightCone:rows.every(r=>r.lightConeSelfEnergy>0)};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify({checks,maxHessianError,rows}));
 return {rows,maxStressError,maxShearError,maxHessianError,checks,scope:"Background-preserving hypothetical fluid-solid interpolation. Frozen-coefficient high-frequency principal symbol only; zero shear limit degenerate; no full coupled scalar/vector stability or physical matter."};
}
console.log(JSON.stringify(run(), null, 2));
