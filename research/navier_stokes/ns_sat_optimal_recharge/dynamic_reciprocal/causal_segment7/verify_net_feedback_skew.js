// Integer regression for normalized joint Riccati cancellation and spectral third central moment.
let seed=2601n;const R=()=>{seed=seed*48271n%2147483647n;return 1n+seed%100n};
let count=0;for(let i=0;i<4096;i++){let D=R()-50n,p=R()-50n,nu=R(),m=R(),s=R()-50n,zrate=2n*(p-nu*m), arate=2n*D+zrate, Dprime=s-2n*D*p-arate*D;if(Dprime+2n*D*D+2n*(zrate+nu*m)*D!==s)throw Error("net rate mismatch");
let n=2+i%8, v=Array.from({length:n},()=>({w:R(),k:R()})),Z=0n,A=0n;for(let c of v){Z+=c.w;A+=c.w*c.k;}let d2=0n,d3=0n,rmean=0n;for(let c of v){let d=c.k*Z-A;d2+=c.w*d*d;d3+=c.w*d*d*d;rmean+=c.w*c.k*d*d;}if(Z*rmean-A*d2!==d3)throw Error("skew mismatch");count++;}
console.log(JSON.stringify({count,passed:true,scope:"Exact finite algebra only; no PDE continuation claim"},null,2));