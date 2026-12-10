// Independent largest-factor and truncated-Mobius cofactor diagnostic; run with Node.
function audit(m){
  const X=10**m,N=10*X,R=Math.ceil(N**.50005),Dmax=64;
  const spf=new Uint32Array(N),lp=new Uint32Array(N),mu=new Int8Array(N),w=new Int8Array(N),pr=[];
  mu[1]=1;lp[1]=1;w[0]=-1;
  for(let n=1;n<N;n++)w[n]=w[Math.floor(n/10)]*(n%2?-1:1);
  for(let p=2;p<N;p++)if(!spf[p]){
    pr.push(p);spf[p]=p;
    if(p*p<N)for(let k=p*p;k<N;k+=p)if(!spf[k])spf[k]=p;
  }
  for(let n=2;n<N;n++){const p=spf[n],c=n/p;lp[n]=Math.max(p,lp[c]);mu[n]=c%p===0?0:-mu[c];}
  const unit=n=>n%2&&n%3&&n%5;
  function gcd(a,b){while(b){let c=a%b;a=b;b=c;}return a;}
  const ps=pr.filter(p=>p<=R&&unit(p)),powers=[];
  for(const p of ps)for(let d=p;d<N;d*=p)powers.push([d,Math.log(p)]);
  const MR=ps.reduce((s,p)=>s+Math.log(p)/(p-1),0);
  const cofmax=Math.floor((N-1)/R),Ds=[11,32,64].filter(d=>d<cofmax);
  if(!Ds.length)throw Error("no diagnostic cutoff");
  const filters=Ds.map(D=>{
    const f=new Int16Array(cofmax+1);
    for(let q=1;q<=D;q++)if(mu[q])for(let c=q;c<=cofmax;c+=q)f[c]+=mu[q];
    for(let c=1;c<=cofmax;c++){
      let t=c,rad=1,fac=[];
      while(t>1){let p=spf[t];rad*=p;fac.push(p);while(t%p===0)t/=p;}
      let v=0;
      for(let mask=0;mask<2**fac.length;mask++){let d=1,s=1;for(let i=0;i<fac.length;i++)if(mask>>i&1){d*=fac[i];s=-s;}if(d<=D)v+=s;}
      if(v!==f[c]||(c===1&&f[c]!==1)||(c>1&&rad<=D&&f[c]!==0))throw Error("filter mismatch "+c);
    }
    return {D,f};
  });
  let checks=0,modelchecks=0,identityMax=0,rows=[];
  const beta=Math.log10(1/Math.tan(Math.PI/22)),scale=X**beta/Math.log(X);
  for(let a=1;a<=9;a++){
    let lo=a*X,hi=lo+X,T0=0,T1=0,P=0;
    const fw=new Float64Array(X),raw=new Int8Array(X),big=new Float64Array(X),co=new Uint32Array(X);
    for(let n=lo;n<hi;n++)if(unit(n)){
      const i=n-lo;raw[i]=w[n];fw[i]=w[n]/Math.log(n);
      if(n%11){T0+=w[n];T1+=fw[i];}
      if(lp[n]===n)P+=w[n];
      if(lp[n]>R){co[i]=n/lp[n];if(co[i]>=R)throw Error("not unique");big[i]=fw[i]*Math.log(lp[n]);}
    }
    const J=new Float64Array(Dmax+1),J0=new Float64Array(Dmax+1);
    for(let q=1;q<=Dmax;q++)if(unit(q)){
      let t=0,s=0;
      for(let n=Math.ceil(lo/q)*q;n<hi;n+=q){t+=big[n-lo];s+=raw[n-lo];}
      for(const [d,logp] of powers){
        const l=q/gcd(q,d)*d;if(l>=hi)continue;
        let z=0;for(let n=Math.ceil(lo/l)*l;n<hi;n+=l)z+=fw[n-lo];
        s-=logp*z;
      }
      J[q]=t;J0[q]=q%11?11/10*Math.log(11)*T1/q:11/q*(T1*(Math.log(q)+MR)-T0);
      identityMax=Math.max(identityMax,Math.abs(s-t));if(Math.abs(s-t)>1e-8*X)throw Error("cofactor divisor identity "+m+" "+q);
      checks++;
    }
    const W=33/8*T1;
    for(const {D,f} of filters){
      let F=0,K=0,removed=0,model=0,expanded=0;
      for(let i=0;i<X;i++)if(co[i]){
        const v=big[i]*f[co[i]];F+=v;
        if(co[i]>1){K+=v;if(f[co[i]]===0)removed++;}
        if(co[i]>1&&co[i]<=D&&v!==0)throw Error("short cofactor not canceled");
      }
      for(let q=1;q<=D;q++)if(unit(q)){expanded+=mu[q]*J[q];model+=mu[q]*J0[q];}
      function AB(Z){let A=0,B=0;for(let k=1;k<=Z;k++)if(gcd(k,330)===1){A+=mu[k]/k;B+=mu[k]*Math.log(k)/k;}return [A,B];}
      const [A]=AB(D),[A1,B1]=AB(D/11);
      const closed=11/10*Math.log(11)*T1*A+(T0-T1*(MR+Math.log(11)))*A1-T1*B1;
      if(Math.abs(F-expanded)>1e-8*X||Math.abs(F-P-K)>1e-8*X||Math.abs(model-closed)>1e-8*X)throw Error("filter expansion mismatch");
      modelchecks+=3;
      rows.push({a,D,prime:P,wheel:W,filtered:F,model,removed,normalized_error:(F-W)/scale,normalized_composite:K/scale,normalized_formula_error:(F-model)/scale});
    }
  }
  return {m,R,cofmax,cofactor_identity_checks:checks,filter_coefficient_checks:cofmax*Ds.length,filter_expansion_checks:modelchecks,max_identity_error:identityMax,rows};
}
console.log(JSON.stringify([3,4,5].map(audit),null,2));
