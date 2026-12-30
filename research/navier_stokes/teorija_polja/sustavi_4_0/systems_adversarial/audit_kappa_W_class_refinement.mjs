// Finite necessary sign refinement from the common W=C-C^3/Q and kappa identities.
// W pairs are not independent; all retained labels are only algebraically compatible.
const S=[-1,0,1],G=[[-1,-1,-1],[0,-1,-1],[1,-1,-1],[1,0,-1],[1,1,-1],[1,1,0],[1,1,1]],F=[[-1,-1],[0,-1],[1,-1],[1,0],[1,1]],L=[[-1,-1],[0,-1],[0,0],[1,-1],[1,0],[1,1]];
const sum=(a,b)=>a===0?[b]:b===0?[a]:a===b?[a]:S;
const strict=(a,b)=>a>=b&&!(a===0&&b===0);
let counts={formal:0,SAT:0,UNSAT:0,inside:0,outside:0,growingOutside:0,kappaForced:0},rows=[];
for(let b=0;b<=1;b++)for(let g=0;g<7;g++)for(let l=0;l<6;l++)for(let f=0;f<5;f++){
 if(b&&G[g][2]!==-1)continue;
 let [p,y,j]=G[g],sd=F[f][1];
 for(let k of S)for(let beta of S)for(let p1 of S)for(let c of S)for(let pw of S)for(let w of S){counts.formal++;
  if(y>=0&&sd<=0&&k!==-1)continue;
  if(!strict(p1,c))continue; // C'=2(P1-nu M3), M3>0
  if(!sum(p,beta*p1).includes(pw))continue; // P_W=positive*P2+beta*P1
  if(!sum(j,beta*c).includes(w))continue; // W'=positive*Q'+beta*C'
  if(!strict(pw,w))continue; // W'/2=P_W-nu B, B>0
  counts.SAT++;if(b)counts.inside++;else {counts.outside++;if(l===5)counts.growingOutside++;}
  // Store only compact row signatures; not actual NS witness labels.
  rows.push([b,g,l,f,k,beta,p1,c,pw,w]);
 }}
counts.UNSAT=counts.formal-counts.SAT;
console.log(JSON.stringify({counts,fields:["safe","G","L","F","signKprime","signBeta","signP1","signCdot","signPW","signWdot"],rows},null,2));
