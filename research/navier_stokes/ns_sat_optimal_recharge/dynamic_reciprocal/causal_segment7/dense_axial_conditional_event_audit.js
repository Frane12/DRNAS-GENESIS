// exact rational arithmetic verifies conditional signed interpolation margins
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const R=(n,d=1n)=>{if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]};
const parse=s=>{let neg=s.startsWith('-');if(neg)s=s.slice(1);const [x,y='']=s.split('.');return R(BigInt((neg?'-':'')+(x||'0')+y),10n**BigInt(y.length));};
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,R(-b[0],b[1])),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const a=parse('.58825'),b=parse('.588375'),c=parse('.5885'),lo=parse('.5883501'),hi=parse('.5884499'),M=parse('297'),err=parse('.001'),h=sub(b,a),curv=div(mul(M,mul(h,h)),parse('8')),margin=add(err,curv),derr=add(div(mul(parse('2'),err),h),mul(M,h));
let checks=0;for(let row of [['.01390089881684542','-.00032881122748662506','-.014557243499591976'],['.013900898811916028','-.0003288112188091219','-.014557243477594461'],['.013897850285935933','-.000331893248660009','-.014560359341281524']]){let [x,y,z]=row.map(parse),s1=div(sub(y,x),h),s2=div(sub(z,y),h),l=add(x,mul(s1,sub(lo,a))),r=add(y,mul(s2,sub(hi,b)));if(!lt(margin,l)||!lt(add(r,margin),parse('0'))||!lt(add(s1,derr),parse('0'))||!lt(add(s2,derr),parse('0')))throw Error('not certified conditional signs');checks+=4;}
console.log(checks+' exact conditional inequalities passed');