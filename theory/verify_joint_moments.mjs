// Exact independent verifier; node theory/verify_joint_moments.mjs
// Signed residue moments, independent of the full digit-sum histogram.
const K=6;
const binom=Array.from({length:K+1},(_,k)=>Array.from({length:k+1},(_,j)=>{
  let v=1n;for(let i=1;i<=j;i++)v=v*BigInt(k-i+1)/BigInt(i);return v;
}));
function moments(m){
  let v=Array.from({length:33},()=>Array(K+1).fill(0n));
  for(let a=0;a<11;a++)v[a][0]=a===0?10n:-1n;
  for(let j=0;j<m;j++){
    let w=Array.from({length:33},()=>Array(K+1).fill(0n));
    let ds=j===0?[1,3,7,9]:j===m-1?[1,2,3,4,5,6,7,8,9]:[0,1,2,3,4,5,6,7,8,9];
    for(let s=0;s<3;s++)for(let a=0;a<11;a++)for(const d of ds){
      let r=((s+d)%3)*11+(a+(j%2?-d:d)+11)%11;
      let x=BigInt(d);
      for(let k=0;k<=K;k++)for(let l=0;l<=k;l++)
        w[r][k]+=binom[k][l]*x**BigInt(k-l)*v[s*11+a][l];
    }
    v=w;
  }
  return Array.from({length:K+1},(_,k)=>-v[11][k]-v[22][k]);
}
const lengths=[...Array.from({length:39},(_,i)=>i+2),64,65,128,129,256,257];
const values=new Map(lengths.map(m=>[m,moments(m)]));
let checks=0;
for(let parity=0;parity<2;parity++){
  const first=2+parity;
  for(let k=0;k<=K;k++){
    let d=Array.from({length:k+1},(_,i)=>values.get(first+2*i)[k]),coeff=[];
    while(d.length){coeff.push(d[0]);d=d.slice(1).map((v,i)=>v-d[i]);}
    for(const m of lengths.filter(m=>m%2===parity)){
      let x=BigInt((m-first)/2),z=0n,b=1n;
      for(let j=0;j<coeff.length;j++){z+=coeff[j]*b;b=b*(x-BigInt(j))/BigInt(j+1);}
      if(z!==values.get(m)[k])throw Error("moment degree failed");
      checks++;
    }
  }
}
for(const [m,v] of values){
  const n=BigInt(m);
  if(v[0]!== (m%2?-2n:2n)||v[1]!== (m%2?113n-9n*n:9n*n+40n))
    throw Error("explicit moment mismatch");
}
console.log(JSON.stringify({lengths:lengths.length,orders:K+1,exact_checks:checks,explicit_checks:2*lengths.length,examples:[2,3,256,257].map(m=>({m,ten_times_moments:values.get(m).map(String)}))},null,2));
