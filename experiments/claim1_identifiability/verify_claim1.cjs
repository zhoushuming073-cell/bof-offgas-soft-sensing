// Run with Node.js: node verify_claim1.cjs
// Synthetic counterexample only: no BOF workbook used.
function verify() {
  let state = 20261202 >>> 0;
  function u() { state=(Math.imul(1664525,state)+1013904223)>>>0; return (state+0.5)/4294967296; }
  function normal() {return Math.sqrt(-2*Math.log(u()))*Math.cos(2*Math.PI*u());}
  function ar(n,a) {const v=[normal()];for(let i=1;i<n;i++)v.push(a*v[i-1]+Math.sqrt(1-a*a)*normal());return v;}
  const n=640, start=100, end=500, maxLag=80, reps=200, tau1=8,tau2=28,r1=32,r2=12;
  const k=[0.25,0.5,0.25];
  function corr(a,b) {let x=0,y=0,xx=0,yy=0,xy=0,N=a.length;for(let i=0;i<N;i++){x+=a[i];y+=b[i];xx+=a[i]*a[i];yy+=b[i]*b[i];xy+=a[i]*b[i];}return (xy-x*y/N)/Math.sqrt((xx-x*x/N)*(yy-y*y/N));}
  function lag(a,b) {const x=a.slice(start,end);let best=-Infinity,idx=0;for(let d=0;d<=maxLag;d++){const c=corr(x,b.slice(start+d,end+d));if(c>best){best=c;idx=d;}}return idx;}
  function sd(a) {const m=a.reduce((s,x)=>s+x,0)/a.length;return Math.sqrt(a.reduce((s,x)=>s+(x-m)**2,0)/a.length);}
  let maxDiff=0;
  const rows=[];
  for(const snr of [0.15,0.5,1,3,Infinity]) {
    const a=[],b=[],c=[],d=[],e=[];
    for(let j=0;j<reps;j++){
      const q=ar(n,0.85).map(x=>4+0.5*Math.tanh(x));
      const at=i=>q[Math.max(0,i)];
      const x1=Array.from({length:n},(_,i)=>at(i-r1));
      const x2=Array.from({length:n},(_,i)=>at(i-r2));
      const out=(x,tau,i)=>k.reduce((s,w,l)=>s+w*x[Math.max(0,i-tau-l)],0);
      const g1=Array.from({length:n},(_,i)=>out(x1,tau1,i));
      const g2=Array.from({length:n},(_,i)=>out(x2,tau2,i));
      // Compare entire sequence, identical prehistory from constant q[0].
      for(let i=0;i<n;i++)maxDiff=Math.max(maxDiff,Math.abs(g1[i]-g2[i]));
      const noise=ar(n,0.7),scale=Number.isFinite(snr)?sd(g1)/sd(noise)/snr:0;
      const y=g1.map((v,i)=>v+scale*noise[i]);
      const est=lag(q,y),anchor=lag(x1,y);
      a.push(est);b.push(Math.abs(est-tau1));c.push(Math.abs(est-tau2));d.push(Math.abs(est-41));e.push(Math.abs(anchor-9));
    }
    const avg=v=>v.reduce((s,x)=>s+x,0)/v.length;
    rows.push({snr_amplitude:Number.isFinite(snr)?snr:"noiseless",n:reps,mean_ccf_lag:avg(a),mae_transport_8s:avg(b),mae_transport_28s:avg(c),mae_total_effective_41s:avg(d),mae_anchored_effective_9s:avg(e),within_6s_effective:d.filter(x=>x<=6).length/reps});
  }
  if(maxDiff>1e-12)throw new Error("Observational equivalence failed");
  return {seed:20261202,dt_s:1,reps_per_snr:reps,transport_pair_s:[tau1,tau2],reaction_pair_s:[r1,r2],kernel:k,common_support:[start,end],lag_search:[0,maxLag],max_observed_difference:maxDiff,minimax_absolute_error_lower_bound_s:(tau2-tau1)/2,rows};
}
if(typeof module!=="undefined"){module.exports=verify;if(require.main===module)console.log(JSON.stringify(verify(),null,2));}
