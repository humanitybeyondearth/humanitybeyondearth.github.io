// HBE 006 tensor perturbation diagnostic
function run(){
 const eps=.01;
 const fields=s=>{const N=1+s+Math.log1p(Math.exp(-2*s))-Math.log(2),f=Math.tanh(s),S=1-f*f;return {p:N*f,t:f/N,U:4*S/N}};
 function build(q,W,h,tensor=true,light=true){
  const n=Math.ceil(Math.log(W/eps)/h),d=Math.log(W/eps)/n,ss=Array.from({length:n+1},(_,i)=>eps*Math.exp(d*i));
  const links=[],m=[],v=[];
  for(let i=0;i<n;i++){
   const x=ss[i],y=ss[i+1],w=i===0?(y-x)/2:(y-ss[i-1])/2;
   const {p,t,U}=fields(x);
   links.push(fields((x+y)/2).p/(y-x));m.push(t*w);v.push(w*((light?p-t:p)*q*q+(tensor?p*U:0)));
  }
  return {links,m,v,n};
 }
 function response(q,W,h,tensor,light){
  const {links,v,n}=build(q,W,h,tensor,light);let g=Infinity;
  for(let i=n-1;i>=0;i--)g=v[i]+(g===Infinity?links[i]:links[i]/(1+links[i]/g));
  return g;
 }
 function mode(q,W,h,B){
  const {links,m,v,n}=build(q,W,h,true,true);
  m[0]+=B;
  function count(l){
   let pivot=links[0]+v[0]-l*m[0],neg=pivot<0?1:0;
   for(let i=1;i<n;i++){
    if(Math.abs(pivot)<1e-100)pivot=-1e-100;
    pivot=links[i-1]+links[i]+v[i]-l*m[i]-links[i-1]**2/pivot;
    if(pivot<0)neg++;
   }return neg;
  }
  let lo=0,hi=1;while(count(hi)===0)hi*=2;
  for(let j=0;j<65;j++){const mid=(lo+hi)/2;if(count(mid))hi=mid;else lo=mid;}
  const lambda=(hi+lo)/2;
  return {lambda,omega:Math.sqrt(q*q+lambda),phaseExcess:q?lambda/(q*q*(Math.sqrt(1+lambda/q**2)+1)):null,n};
 }
 const responseRows=[.00001,.001,.01,.1,1,10].map(q=>{
  let W=Math.max(2,25/q),t=response(q,W,.005,true,false),l=response(q,W,.005,true,true),s=response(q,W,.005,false,false);
  return {q,scalarStatic:s,tensorStatic:t,tensorLightCone:l,ratioB1e6:1e6*q*q/(1e6*q*q+t),gridError:Math.abs(response(q,W,.01,true,false)/t-1),lightGridError:Math.abs(response(q,W,.01,true,true)/l-1),outerError:Math.abs(response(q,Math.max(2,35/q),.005,true,false)/t-1)};
 });
 const modes=[];for(const W of [30,100,300])for(const q of [0,.001,.01,.1])for(const B of [1e4,1e6]){
  const fine=mode(q,W,.005,B),coarse=mode(q,W,.01,B);
  modes.push({W,q,B,...fine,relativeGridError:Math.abs(coarse.lambda/fine.lambda-1)});
 }
 const checks={reproduce005:Math.abs(responseRows[3].scalarStatic/.14738589318158352-1)<1e-10,tensorRaisesStatic:responseRows.every(r=>r.tensorStatic>r.scalarStatic),lightConePositive:responseRows.every(r=>r.tensorLightCone>0),responseConvergence:responseRows.every(r=>Math.max(r.gridError,r.lightGridError,r.outerError)<.0002),finiteModesPositive:modes.every(r=>r.lambda>0),modeConvergence:modes.every(r=>r.relativeGridError<.0002)};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify({checks,responseRows,modes}));
 return {eps,responseRows,modes,checks,scope:"TT helicity-2 only; boundary kinetic term diagnostic, no full coupled gravitational brane solution."};
}
console.log(JSON.stringify(run(), null, 2));
