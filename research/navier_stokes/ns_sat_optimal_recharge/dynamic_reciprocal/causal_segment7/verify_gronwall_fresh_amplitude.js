// Integer regression of exact own/partner lower bound and both tail inequalities.
let state=1721n; const r=()=>{state=(state*48271n)%2147483647n;return 1n+state%100n};
const c2=2n,C=17n,K=17n; // c=2, K=2C/c=17
let count=0, disparate=0, comparable=0;
for(let i=0;i<4096;i++){
 let u=r(),v=r();if(u>v)[u,v]=[v,u];const gu=r(),gv=r();
 const O=u*gu+v*gv, P=v*gu+u*gv, old=c2*O-C*P, fresh=O-C*v*gu-(v<=K*u?C*u*gv:0n);
 if(old<fresh)throw Error("own-partner");
 if(v>K*u)disparate++;else comparable++;
 const speeds=Array.from({length:8},r), weights=Array.from({length:8},r), L=r();
 let l1=0n,e2=0n,y3=0n;for(let j=0;j<speeds.length;j++){let s=speeds[j],w=weights[j];e2+=w*s*s;y3+=w*s*s*s;if(s>=L)l1+=w*s;}
 if(l1*L>e2||l1*L*L>y3)throw Error("tail");
 count++;
}
console.log(JSON.stringify({count,disparate,comparable,passed:true,scope:"Integer algebra only; no full NS or cumulative certificate"},null,2));