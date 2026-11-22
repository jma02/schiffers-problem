// Exploratory floating-point search for a forward-reading satellite cone.
// Usage: node soft-forward-satellite-scan.js [dimensionless sphere radius ...]
function bessel(t, count) {
  const j = Array(count + 52).fill(0);
  j[j.length - 2] = 1;
  for (let q = j.length - 2; q > 0; --q) j[q-1] = (2*q+1)*j[q]/t-j[q+1];
  const j0 = Math.sin(t)/t, j1 = (j0-Math.cos(t))/t;
  const scale = Math.abs(j0) >= Math.abs(j1) ? j0/j[0] : j1/j[1];
  const y = [-Math.cos(t)/t, -Math.cos(t)/(t*t)-Math.sin(t)/t];
  for (let q=1;q<count;q++) y.push((2*q+1)*y[q]/t-y[q-1]);
  return [j.slice(0,count+1).map(v=>v*scale), y];
}
function fieldCoefficients(a, r, count) {
  const [j,y] = bessel(a,count), [jr,yr] = bessel(r,count);
  const coeff = [];
  for (let l=0;l<=count;l++){
    const den=j[l]*j[l]+y[l]*y[l], re=j[l]*j[l]/den, im=-j[l]*y[l]/den;
    const x=-(2*l+1)*(re*jr[l]-im*yr[l]), w=-(2*l+1)*(im*jr[l]+re*yr[l]);
    coeff.push([[x,w],[-w,x],[-x,-w],[w,-x]][l%4]);
  }
  return coeff;
}
function total(r,mu,coeff) {
  let x=Math.cos(r*mu),y=Math.sin(r*mu),p=1,prev=0;
  for(let l=0;l<coeff.length;l++) {
    x+=p*coeff[l][0]; y+=p*coeff[l][1];
    const next=((2*l+1)*mu*p-l*prev)/(l+1); prev=p; p=next;
  }
  return [x,y];
}
for(const a of process.argv.slice(2).map(Number)){
  let bestPlus=null,bestMinus=null;
  for(let i=1;i<=50;i++) {
    const r=a+i/10;
    const c=fieldCoefficients(a,r,Math.ceil(a+25));
    for(let j=0;j<=40;j++){
      const mu=j/40, [x,y]=total(r,mu,c), [u,v]=total(r,-mu,c);
      const re=x*u-y*v,im=x*v+y*u;
      if(re>=-.005) continue;
      const record=[r,mu,re,im];
      if(im>0 && (!bestPlus || re<bestPlus[2])) bestPlus=record;
      if(im<0 && (!bestMinus || re<bestMinus[2])) bestMinus=record;
    }
  }
  console.log(a, bestPlus, bestMinus);
}
