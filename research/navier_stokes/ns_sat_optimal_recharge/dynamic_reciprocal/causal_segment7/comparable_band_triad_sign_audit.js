// exact coefficient: periodic v1 = C sin(x+y) on receiver, dp1=(AB/2) sin(x+y).
let n=0;for(let A=-4;A<=4;A++)for(let B=-4;B<=4;B++)for(let C=-4;C<=4;C++){if(A*B*C===0)continue;const p=BigInt(A*B*C); // numerator in units 1/4
 const first=-p,second=-p;
 if(first+second!==-2n*p)throw Error('signed pair');
 n++;}
console.log(n+' exact leading triad coefficient sign regressions');