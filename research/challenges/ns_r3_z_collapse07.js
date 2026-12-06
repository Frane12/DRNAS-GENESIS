"use strict";
// Exact arithmetic replay; not a continuum theorem checker.
function exactAudit(){
 const require=(v,m)=>{if(!v)throw Error(m)};
 let profiles=0,weighted=0,young=0,power=0,scaling=0;
 const lengths=[[1,1,1,1,1],[1,2,3,2,1],[3,1,2,1,3]].map(a=>a.map(BigInt));
 for(let q=0;q<625;q++){
   let k=q, f=[0n];
   for(let j=0;j<4;j++){f.push(BigInt(k%5-2));k=Math.floor(k/5)}
   f.push(0n);
   const max=f.reduce((a,b)=>a>b*b?a:b*b,0n);
   for(const L of lengths){
     const m=L.map((d,i)=>d*(f[i]**2n+f[i]*f[i+1]+f[i+1]**2n));
     const z3=m.reduce((a,b)=>a+b,0n);
     const g6=L.reduce((a,d,i)=>a+(6n/d)*(f[i+1]-f[i])**2n,0n);
     require(18n*max*max<=z3*g6,"one-dimensional H1 trace");
     profiles++;
     for(let mask=0;mask<32;mask++){
       let B=0n,W3=0n;
       for(let j=0;j<5;j++)if(mask&(1<<j)){const v=BigInt(j+1);B+=v*L[j];W3+=v*m[j]}
       require(2n*W3*W3<=B*B*z3*g6,"weighted axial form");
       weighted++;
     }
   }
 }
 for(let nu=1n;nu<=8n;nu++)for(let B=0n;B<=16n;B++)for(let w=0n;w<=12n;w++)for(let d=0n;d<=12n;d++){
   require(4n*nu*B*w*d-4n*nu*nu*d*d<=B*B*w*w,"Young square");
   young++;
 }
 for(let alpha=0;alpha<=32;alpha++)for(let beta=0;beta<=32;beta++){
   require((2*(alpha-beta)>-16)===(alpha>beta-8),"integrability exponent");
   power++;
 }
 for(let k=1n;k<=32n;k++)for(let a=1n;a<=16n;a++)for(let h=1n;h<=8n;h++){
   require((k*k*a*h)**2n===k**4n*(a*h)**2n,"axial square scaling");
   require((k*k*a)**3n===k**6n*a**3n,"volume threshold scaling squared");
   scaling++;
 }
 require(36n*5n**3n<9n*8n**3n,"safe weak norm threshold");
 require(36n*2n**3n*49n>22n**2n*3n**3n,"above threshold negative control");
 return {status:"PASS",piecewise_linear_profiles:profiles,weighted_axial_inequalities:weighted,young_square_fixtures:young,integrability_exponent_fixtures:power,scaling_fixtures:scaling,scope:"finite exact arithmetic only; no PDE trajectory or native certificate",native_CORE:"NOT_RUN",independent_continuum_review:"PENDING",universal_regularity:"UNKNOWN"};
}
console.log(JSON.stringify(exactAudit()));
