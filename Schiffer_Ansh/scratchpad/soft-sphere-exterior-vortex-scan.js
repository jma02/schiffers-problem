// Meridian winding search for the physical sound-soft sphere, scaled k=1.
'use strict';
function sphere(a) {
  const L=Math.ceil(a+6*Math.sqrt(a+1)+20);
  let j=Array(L+65).fill(0); j[L+63]=1;
  for(let l=L+63;l>0;l--) j[l-1]=(2*l+1)*j[l]/a-j[l+1];
  const j0=Math.sin(a)/a,j1=j0/a-Math.cos(a)/a;
  const scale=Math.abs(j0)>Math.abs(j1)?j0/j[0]:j1/j[1];
  j=j.map(x=>x*scale);
  let y0=-Math.cos(a)/a,y1=y0/a-Math.sin(a)/a;
  const cr=[],ci=[];
  for(let l=0;l<=L;l++){
    const z=l===0?y0:y1;
    const n=j[l]**2+z*z;
    const re=(2*l+1)*j[l]*j[l]/n, im=-(2*l+1)*j[l]*z/n;
    cr.push([re,-im,-re,im][l%4]);ci.push([im,re,-im,-re][l%4]);
    if(l){const next=(2*l+1)*y1/a-y0;y0=y1;y1=next;}
  }
  return function row(r) {
    let hr0=Math.sin(r)/r,hi0=-Math.cos(r)/r;
    let hr1=hr0/r-Math.cos(r)/r,hi1=hi0/r-Math.sin(r)/r;
    const ar=[],ai=[];
    for(let l=0;l<=L;l++){
      const x=l?hr1:hr0,y=l?hi1:hi0;
      ar.push(cr[l]*x-ci[l]*y);ai.push(ci[l]*x+cr[l]*y);
      if(l){const near=(2*l+1)/r;const nx=near*hr1-hr0,ny=near*hi1-hi0;hr0=hr1;hr1=nx;hi0=hi1;hi1=ny;}
    }
    return mu=>{
      let re=Math.cos(r*mu),im=Math.sin(r*mu),p=1,q=mu;
      for(let l=0;l<=L;l++){
        const u=l?q:p;re-=ar[l]*u;im-=ai[l]*u;
        if(l){const n=((2*l+1)*mu*q-l*p)/(l+1);p=q;q=n;}
      }
      return [re,im];
    };
  };
}
if(require.main===module){
  for(const a of process.argv.slice(2).map(Number)){
    const field=sphere(a),nr=240,na=Math.ceil(14*a+170);
    const rs=Array.from({length:nr+1},(_,j)=>a+0.002+Math.pow(j/nr,1.55)*Math.max(13,2*a));
    let old,hits=[];
    for(let j=0;j<=nr;j++){
      const val=field(rs[j]);const row=Array.from({length:na+1},(_,i)=>Math.atan2(...val(Math.cos(i*Math.PI/na)).reverse()));
      if(j)for(let i=0;i<na;i++){
        const args=[old[i],old[i+1],row[i+1],row[i],old[i]];let sum=0;
        for(let s=0;s<4;s++){let v=args[s+1]-args[s];if(v>Math.PI)v-=2*Math.PI;if(v< -Math.PI)v+=2*Math.PI;sum+=v;}
        if(Math.abs(sum)>Math.PI)hits.push({r:[rs[j-1],rs[j]],mu:[Math.cos(i*Math.PI/na),Math.cos((i+1)*Math.PI/na)],deg:Math.sign(sum)});
      } old=row;
    }
    console.log(JSON.stringify({a,n:hits.length,first:hits.slice(0,3)}));
  }
}
module.exports={sphere};
