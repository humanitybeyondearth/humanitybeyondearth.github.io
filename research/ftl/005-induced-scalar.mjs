// HBE 005 static scalar screening
function run(){
 const p=s=>(1+Math.log(Math.cosh(Math.min(s,20)))+Math.max(0,s-20))*Math.tanh(s);
 // stable logcosh
 const pp=s=>(1+s+Math.log1p(Math.exp(-2*s))-Math.log(2))*Math.tanh(s);
 const eps=.01;
 function response(q,h,outer=25){
   const end=Math.max(2,outer/q),n=Math.ceil(Math.log(end/eps)/h),step=Math.log(end/eps)/n;
   const s=i=>eps*Math.exp(step*i);
   let g=Infinity;
   for(let i=n-1;i>=0;i--){
      const x=s(i),y=s(i+1),mid=(x+y)/2,d=y-x;
      const link=pp(mid)/d;
      const width=i===0?d/2:(y-s(i-1))/2;
      const mass=q*q*pp(x)*width;
      g=mass+(g===Infinity?link:link/(1+link/g));
   }
   return {g,n};
 }
 const Bvals=[100,1e4,1e6],qs=[1e-5,1e-4,.001,.01,.1,1,10];
 const rows=qs.map(q=>{
  const coarse=response(q,.01),fine=response(q,.005),far=response(q,.005,35);
  return {q,bulkSelfEnergy:fine.g,n:fine.n,relativeGridError:Math.abs(coarse.g/fine.g-1),relativeOuterError:Math.abs(far.g/fine.g-1),normalizedResponse:Bvals.map(B=>({B,ratio:B*q*q/(B*q*q+fine.g)}))};
 });
 const norm=[1,10,100,1000,10000].map(W=>{const l=W+Math.log1p(Math.exp(-2*W))-Math.log(2),It=Math.log1p(l),Ix=l+l*l/2;return {W,It,Ix,speedB1e6:Math.sqrt((1e6+Ix)/(1e6+It)),BForRelativeSpeed1e15:Math.max(0,(Ix-It)/2.000000000000001e-15-It)}});
 const checks={priorIt:Math.abs(norm[1].It-2.3328089964825574)<1e-12,priorIx:Math.abs(norm[4].Ix-50003068.07527372)<1e-7,positive:rows.every(r=>r.bulkSelfEnergy>0),grid:rows.every(r=>r.relativeGridError<1e-4),outer:rows.every(r=>r.relativeOuterError<1e-4),inducedImproves:rows.every(r=>r.normalizedResponse.every((v,i)=>!i||v.ratio>r.normalizedResponse[i-1].ratio)),infraredLeakage:rows[0].normalizedResponse[2].ratio<.01,shortScaleRecovery:rows[6].normalizedResponse[0].ratio>.99};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify({checks,rows}));
 return {eps,Bvals,rows,norm,checks,scope:"Static scalar annulus diagnostic; dimensionless q=kR, positive ring-localized kinetic coefficient B; not a tensor perturbation or physical brane source."};
}
console.log(JSON.stringify(run(), null, 2));
