// HBE FTL-002: restricted shift-only geometry; not a physical drive.
function run() {
 const c=299792458,G=6.67430e-11,hbar=1.054571817e-34, beta=1.1,a=1,b=10,L=1;
 const C=c**4*beta**2/G;
 const q=t=>1-10*t**3+15*t**4-6*t**5;
 const dq=t=>-30*t**2*(1-t)**2;
 function simpson(fn,l,r,n=10000){let s=fn(l)+fn(r),h=(r-l)/n;for(let i=1;i<n;i++)s+=(i%2?4:2)*fn(l+i*h);return s*h/3;}
 const S=simpson(t=>dq(t)**2,0,1);
 const axial=2*a+2*L*simpson(t=>q(t)**2,0,1);
 const sphere=C/12*a*b/(b-a)*S;
 const ellipsoids=[0.1,0.5,1,2,10,100].map(k=>({transverseAspect:k,energy:sphere, note:"equal y,z scaling; fixed x scale"}));
 const cylinders=[10,100,1e3,1e6,1e12,1e26].map(B=>({B,lower:C*a/(8*Math.log(B/a)),smooth:C/16*axial*S/Math.log(B/a)}));
 const profile=x=>{let r=Math.abs(x);if(r<=a)return 1;if(r>=b)return 0;return q((1-a/r)/(1-a/b));};
 function ray(v,dt){let x=0;const f=x=>1-v+v*profile(x);for(let t=0;t<1000;t+=dt){let k1=f(x),k2=f(x+dt*k1/2),k3=f(x+dt*k2/2),k4=f(x+dt*k3);x+=dt*(k1+2*k2+2*k3+k4)/6;if(x>=b)return {crossed:true,x,ct:t+dt};}return {crossed:false,x,ct:1000};}
 let lo=a,hi=b;for(let i=0;i<80;i++){let m=(lo+hi)/2;if(profile(m)>1-1/beta)lo=m;else hi=m;}
 const horizon=(lo+hi)/2;
 const rays=[0.9,1,1.1,2].map(v=>({v,coarse:ray(v,0.04),fine:ray(v,0.02)}));
 const casimir=-(Math.PI**2*hbar*c)/(720*(1e-8)**4);
 const wormhole=[0,0.9,0.999999].map(bp=>({bprime:bp,radialNEC:c**4/(8*Math.PI*G)*(bp-1)}));
 const checks={quinticIntegral:Math.abs(S-10/7)<1e-10,axialIntegral:Math.abs(axial-(2+2*181/462))<1e-10,quadratureConvergence:Math.abs(S-simpson(t=>dq(t)**2,0,1,1000))<1e-10,subLightCrosses:rays[0].fine.crossed,superLightTrapped:!rays[2].fine.crossed,rayConvergence:Math.abs(rays[2].fine.x-horizon)<1e-6&&Math.abs(rays[2].coarse.x-horizon)<1e-6,cylinderBound:cylinders.every(x=>x.smooth>=x.lower)};
 if(Object.values(checks).some(v=>!v)) throw Error(JSON.stringify(checks));
 return {constants:{c,G,hbar,beta,a,b,L},sphere,ellipsoids,cylinders,horizon,rays,casimir,wormhole,checks,solarYears:cylinders[2].smooth/3.828e26/31557600,casimirGapSphere:sphere/(Math.abs(casimir)*4*Math.PI/3*(b**3-a**3))};
}
console.log(JSON.stringify(run(), null, 2));
