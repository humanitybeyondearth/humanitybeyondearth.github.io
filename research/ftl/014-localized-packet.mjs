function run(){
 // natural units. f(k)=N sqrt(k) exp(-k), N=1/sqrt(3pi/2).
 // mode U=C integral d³k exp(-k-i kt+i k.x)=8pi C a/(a²+R²)²
 const C=1/(Math.sqrt(1.5*Math.PI)*Math.sqrt(2)*(2*Math.PI)**1.5), K=8*Math.PI*C;
 // complex arithmetic
 const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], add=([a,b],[c,d])=>[a+c,b+d], sc=([a,b],s)=>[a*s,b*s], inv=([a,b])=>[a/(a*a+b*b),-b/(a*a+b*b)];
 function grad(t,x){const a=[1,t], D=add(mul(a,a),[x.reduce((s,v)=>s+v*v,0),0]), I=inv(D), I2=mul(I,I),I3=mul(I2,I);return [sc(mul([0,1],add(I2,sc(mul(mul(a,a),I3),-4))),K),...x.map(v=>sc(mul(a,I3),-4*K*v))]}
 function stress(t,x,r){const g=grad(t,x),n=Math.sinh(r)**2,m=Math.sinh(r)*Math.cosh(r);const P=g.map(([a,b])=>g.map(([c,d])=>2*(n*(a*c+b*d)+m*(a*c-b*d))));const tr=-P[0][0]+P[1][1]+P[2][2]+P[3][3];return P.map((row,i)=>row.map((v,j)=>v-(i===j?.5*(i===0?-1:1)*tr:0)))}
 function nullval(t,b,r){const T=stress(t,[b,0,t],r);return T[0][0]+2*T[0][3]+T[3][3]}
 function simp(fn,a,b,N){let s=fn(a)+fn(b);for(let i=1;i<N;i++)s+=(i%2?4:2)*fn(a+(b-a)*i/N);return s*(b-a)/(3*N)}
 // on null ray U=K(1+it)/(1+b²+2it)²; derivative g0+g3.
 // integral |U'|² via numerical quadrature, anomalous integral vanishes by lower-half frequency support (pole upper half t).
 const rows=[];for(const b of [0,.5,1,2,4])for(const r of [.1,.5,1,2]){
 const integrate=N=>simp(y=>{if(Math.abs(y)>=Math.PI/2)return 0;const t=Math.tan(y);return nullval(t,b,r)/(Math.cos(y)**2)},-Math.PI/2,Math.PI/2,N);
 const a=integrate(4096),v=integrate(8192);const local=nullval(0,b,r);rows.push({b,r,local,ANEC:v,meshError:Math.abs(a-v),energy:2*Math.sinh(r)**2});
 }
 // conservation ∂^μ T_mu nu finite difference
 let maxResidual=0;for(const t of [0,.3,1])for(const x of [[0,0,0],[.4,.2,.7],[1,2,3]]){let div=[0,0,0,0];const q=[t,...x],h=1e-5;for(let i=0;i<4;i++){let p=q.slice(),m=q.slice();p[i]+=h;m[i]-=h;const A=stress(p[0],p.slice(1),.5),B=stress(m[0],m.slice(1),.5);for(let j=0;j<4;j++)div[j]+=(i===0?-1:1)*(A[i][j]-B[i][j])/(2*h)}maxResidual=Math.max(maxResidual,...div.map(Math.abs))}
 const norm=4*Math.PI/(1.5*Math.PI)*simp(k=>k**3*Math.exp(-2*k),0,40,8192);
 const energy=4*Math.PI/(1.5*Math.PI)*simp(k=>k**4*Math.exp(-2*k),0,40,8192);
 const prior=-(1-Math.exp(-1))/2;
 const checks={norm:Math.abs(norm-1)<1e-8,energy:Math.abs(energy-2)<1e-8,conservation:maxResidual<1e-8,negativeLocal:rows.some(x=>x.local<0),positiveANEC:rows.every(x=>x.ANEC>0),mesh:rows.every(x=>x.meshError<1e-8),prior:Math.abs(prior-(Math.sinh(.5)**2-Math.sinh(.5)*Math.cosh(.5)))<1e-14};
 if(!Object.values(checks).every(Boolean))throw Error(JSON.stringify({checks,rows,norm,energy,maxResidual}));
 return {norm,energy,maxResidual,prior,rows,checks};
}
console.log(JSON.stringify(run(),null,2));
