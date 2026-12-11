// HBE classical source reconstruction
function run(){
 const a=1;let maxStressError=0,maxEomError=0,minKinetic=Infinity,maxFD=0;
 function coefficients(s){
  const t=Math.tanh(s),S=1/Math.cosh(s)**2,N=1+a*Math.log(Math.cosh(s)),g=a*t/N;
  const C=2*a*S/N,D=(2+a/N)*S,V=-2*C,Cp=C*(-2*t-g);
  return {t,S,N,g,C,D,V,Cp,Vp:-2*Cp};
 }
 for(let i=0;i<=2000;i++){
  const s=i/200, {S,N,g,C,D,V,Cp,Vp}=coefficients(s);
  const K=(3*C+2*D)/2,rho=K+V,px=C-rho,ps=D-rho;
  maxStressError=Math.max(maxStressError,Math.abs(rho-2*S),Math.abs(px-(2*a/N-2)*S),Math.abs(ps-a*S/N));
  maxEomError=Math.max(maxEomError,Math.abs(D*g-1.5*Cp-Vp));
  minKinetic=Math.min(minKinetic,C,D);
  const h=1e-5,fd=(coefficients(s+h).V-coefficients(s-h).V)/(2*h);
  maxFD=Math.max(maxFD,Math.abs(fd-Vp));
 }
 const checks={positiveKinetic:minKinetic>0,stressMatch:maxStressError<1e-12,radialEom:maxEomError<1e-12,finiteDifference:maxFD<1e-8};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify(checks));
 return {a,points:2001,maxStressError,maxEomError,minKinetic,maxFD,checks,scope:"Reconstructed classical nonlinear sigma model, not Standard Model matter. Positive target metric implies conventional principal kinetic sign locally, not full stability."};
}
console.log(JSON.stringify(run(), null, 2));
