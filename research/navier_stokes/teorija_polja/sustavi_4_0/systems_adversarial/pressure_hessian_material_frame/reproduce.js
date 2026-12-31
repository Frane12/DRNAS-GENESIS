// Full 2D3C t=0 derivative of the positive pressure-Hessian quadratic form
// Cell mean, A=nu=1; scalar initial theta=L*(f_delta-mean f_delta).
function calc(N,delta,L=4){
const x=Array.from({length:N},(_,i)=>{const a=2*Math.PI*(i+.5)/N;return {s2:Math.sin(a)**2,c2:Math.cos(2*a),d:2-2*Math.cos(a)}});
let mf=0,fa=0,f2a=0,ma=0,grad=0,checkH=0;
for(const a of x)for(const b of x){const q=delta*delta+a.d+b.d,c=a.c2*b.c2,w=(1-c)/2,f=1/Math.sqrt(q),G=6*c-2;
mf+=f;fa+=G*f;f2a+=G*f*f;ma+=G;grad+=2*w*(a.s2+b.s2)/(q*q*q);
}
const n=N*N;mf/=n;fa/=n;f2a/=n;ma/=n;grad/=n;
const J=f2a-2*mf*fa+mf*mf*ma-grad;
return {N,delta,L,meanF:mf,verticalDerivative:J,rawHessianDerivative:-4.5+L*L*J,requiredL:J>0?Math.sqrt(4.5/J):null};
}
const results=[];for(const delta of [.1,.04,.02,.01,.005])for(const N of [512,1024,2048])results.push(calc(N,delta));console.log(JSON.stringify(results,null,2));
