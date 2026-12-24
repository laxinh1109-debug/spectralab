'use strict';
const Spectra = {
  parse(text) {
    const rows = text.trim().split(/\r?\n/).filter(s => s.trim());
    const points = [];
    for (const [i, row] of rows.entries()) {
      const parts = (/[,;\t]/.test(row) ? row.split(/[,;\t]/).map(v=>v.trim()) : row.trim().split(/\s+/));
      if (i === 0 && parts.length === 2 && /[a-z]/i.test(parts[0]) && !Number.isFinite(Number(parts[0]))) continue;
      if (parts.length !== 2 || parts.some(p => !p || !Number.isFinite(Number(p)))) throw Error('Invalid row ' + (i+1));
      points.push(parts.map(Number));
    }
    points.sort((a,b)=>b[0]-a[0]);
    if(points.length<3 || points.some((p,i)=>i && p[0]===points[i-1][0])) throw Error('Need at least three unique wavenumbers.');
    return points;
  },
  process(points, window=1, baseline=false, normalize=false) {
    if(!Number.isInteger(window)||window<1||window>101||window%2===0) throw Error('Window must be odd, 1–101.');
    const r=(window-1)/2;
    let out=points.map(([x,y],i)=>{const a=points.slice(Math.max(0,i-r),i+r+1);return [x,a.reduce((s,p)=>s+p[1],0)/a.length]});
    if(baseline){const [x0,y0]=out[0], [x1,y1]=out[out.length-1];out=out.map(([x,y])=>[x,y-y0-(y1-y0)*(x-x0)/(x1-x0)]);}
    if(normalize){let lo=Infinity,hi=-Infinity;for(const [,y] of out){lo=Math.min(lo,y);hi=Math.max(hi,y)}out=out.map(([x,y])=>[x,hi===lo?0:(y-lo)/(hi-lo)]);}
    return out;
  },
  peaks(points,threshold){if(!Number.isFinite(threshold)||threshold<0||threshold>1)throw Error('Height must be 0–1.');let lo=Infinity,hi=-Infinity;for(const [,y] of points){lo=Math.min(lo,y);hi=Math.max(hi,y)}return points.filter((p,i)=>i>0&&i<points.length-1&&p[1]>points[i-1][1]&&p[1]>points[i+1][1]&&p[1]>=lo+threshold*(hi-lo));}
};
if(typeof module!=='undefined')module.exports=Spectra;
// Interpolate a descending, unique coordinate grid without extrapolation.
Spectra.interpolate = function(points, x) {
  if (x > points[0][0] || x < points.at(-1)[0]) throw Error('Outside reference range.');
  let a=0,b=points.length-1;
  while(b-a>1){const m=(a+b)>>1;if(points[m][0]>=x)a=m;else b=m;}
  const [x0,y0]=points[a], [x1,y1]=points[b];
  return y0+(y1-y0)*(x-x0)/(x1-x0);
};
// Pearson correlation on a uniform grid restricted to common coverage.
Spectra.compare = function(a,b) {
  const hi=Math.min(a[0][0],b[0][0]),lo=Math.max(a.at(-1)[0],b.at(-1)[0]);
  if(hi<=lo)throw Error('No overlapping spectral range.');
  const coverage=(hi-lo)/(a[0][0]-a.at(-1)[0]);
  if(coverage<0.8)throw Error('Reference covers less than 80% of sample range.');
  const n=Math.min(1000,a.length,b.length), u=[],v=[];
  for(let i=0;i<n;i++){const x=i===n-1?lo:hi-(hi-lo)*i/(n-1);u.push(this.interpolate(a,x));v.push(this.interpolate(b,x));}
  const su=Math.max(...u.map(Math.abs)),sv=Math.max(...v.map(Math.abs));
  if(!su||!sv)throw Error('Correlation undefined for constant spectrum.');
  for(let i=0;i<n;i++){u[i]/=su;v[i]/=sv;}
  const mean=z=>z.reduce((s,x)=>s+x,0)/n, mu=mean(u),mv=mean(v);
  let xy=0,xx=0,yy=0;
  for(let i=0;i<n;i++){const x=u[i]-mu,y=v[i]-mv;xy+=x*y;xx+=x*x;yy+=y*y;}
  if(!xx||!yy)throw Error('Correlation undefined for constant spectrum.');
  return {correlation:Math.max(-1,Math.min(1,xy/Math.sqrt(xx)/Math.sqrt(yy))),coverage,n,hi,lo};
};
// Local quadratic regression on a uniform grid, including one-sided edge fits.
Spectra.sg = function(points, w) {
  if(w===1)return points.map(p=>p.slice());
  if(!Number.isInteger(w)||w<3||w>101||w%2===0||w>points.length)throw Error('Invalid odd smoothing window.');
  const dx=points[1][0]-points[0][0];
  if(points.some((p,i)=>i&&Math.abs((p[0]-points[i-1][0])/dx-1)>1e-6))throw Error('Smoothing requires a uniform coordinate grid.');
  return points.map(([x,y],i)=>{
    const start=Math.max(0,Math.min(i-(w-1)/2,points.length-w));
    const a=Array.from({length:3},()=>[0,0,0,0]);
    for(let j=start;j<start+w;j++){const t=(j-i)/w;for(let k=0;k<3;k++){for(let l=0;l<3;l++)a[k][l]+=t**(k+l);a[k][3]+=points[j][1]*t**k;}}
    for(let k=0;k<3;k++){const d=a[k][k];for(let l=k;l<4;l++)a[k][l]/=d;for(let j=0;j<3;j++)if(j!==k){const f=a[j][k];for(let l=k;l<4;l++)a[j][l]-=f*a[k][l];}}
    return [x,a[0][3]];
  });
};
const oldParse=Spectra.parse;
Spectra.parse=function(text){const p=oldParse(text);if(p.length>20000||p.some(([x,y])=>Math.abs(x)>1e9||Math.abs(y)>1e100))throw Error('Input outside supported numeric or size limits.');return p;};
const oldProcess=Spectra.process;
Spectra.process=function(p,w=1,b=false,n=false){const out=oldProcess(this.sg(p,w),1,b,n);if(out.some(q=>!Number.isFinite(q[1])))throw Error('Nonfinite output.');return out;};
Spectra.peakDetails=function(p,threshold){
 if(!Number.isFinite(threshold)||threshold<0||threshold>1)throw Error('Height must be 0–1.');
 const y=p.map(q=>q[1]), lo=Math.min(...y),hi=Math.max(...y),out=[];
 for(let i=1;i<y.length-1;i++){
  if(y[i]<=y[i-1])continue;let j=i;while(j+1<y.length&&y[j+1]===y[i])j++;
  if(j===y.length-1||y[j+1]>=y[i]){i=j;continue;}
  const k=Math.floor((i+j)/2);i=j;if(y[k]<lo+threshold*(hi-lo))continue;
  let l=k,r=k,lb=k,rb=k;while(l>0&&y[l-1]<=y[k]){l--;if(y[l]<y[lb])lb=l;}while(r<y.length-1&&y[r+1]<=y[k]){r++;if(y[r]<y[rb])rb=r;}
  const prom=y[k]-Math.max(y[lb],y[rb]),h=y[k]-prom/2;
  l=k;r=k;while(l>lb&&y[l]>h)l--;while(r<rb&&y[r]>h)r++;
  const cross=(a,b)=>y[a]===h?p[a][0]:p[a][0]+(p[b][0]-p[a][0])*(h-y[a])/(y[b]-y[a]);
  out.push([p[k][0],y[k],prom,Math.abs(cross(l,l+1)-cross(r,r-1))]);
 }return out;
};
Spectra.peaks=function(p,t){return this.peakDetails(p,t).map(q=>q.slice(0,2));};
// Asymmetric penalized least squares on a uniform grid. Banded Cholesky.
Spectra.alsFit=function(p,lambda=1e5,asym=.01,iterations=20,tol=0.001){
 if(!(lambda>=1&&lambda<=1e9&&asym>0&&asym<.5&&Number.isInteger(iterations)&&iterations>=1&&iterations<=100&&Number.isFinite(tol)&&tol>=0&&tol<1))throw Error('Invalid baseline parameters.');
 const n=p.length,dx=p[1][0]-p[0][0];if(p.some((q,i)=>i&&Math.abs((q[0]-p[i-1][0])/dx-1)>1e-6))throw Error('ALS requires uniform sampling.');
 const scale=Math.max(...p.map(q=>Math.abs(q[1])))||1,y=p.map(q=>q[1]/scale),w=Array(n).fill(1);let z,delta=Infinity,used=0;
 const d=Array(n).fill(0),e=Array(n).fill(0),f=Array(n).fill(0);
 for(let i=0;i<n-2;i++){d[i]+=lambda;d[i+1]+=4*lambda;d[i+2]+=lambda;e[i+1]-=2*lambda;e[i+2]-=2*lambda;f[i+2]+=lambda;}
 for(let k=0;k<iterations;k++){const a=[],b=[],c=[],v=[];for(let i=0;i<n;i++){c[i]=i>1?f[i]/a[i-2]:0;b[i]=i>0?(e[i]-c[i]*(b[i-1]||0))/a[i-1]:0;a[i]=Math.sqrt(d[i]+w[i]-b[i]**2-c[i]**2);v[i]=(w[i]*y[i]-b[i]*(v[i-1]||0)-c[i]*(v[i-2]||0))/a[i];}z=Array(n).fill(0);for(let i=n-1;i>=0;i--)z[i]=(v[i]-(b[i+1]||0)*(z[i+1]||0)-(c[i+2]||0)*(z[i+2]||0))/a[i];let diff=0,norm=0;for(let i=0;i<n;i++){const nw=y[i]>z[i]?asym:1-asym;diff+=(nw-w[i])**2;norm+=w[i]**2;w[i]=nw;}delta=Math.sqrt(diff/norm);used=k+1;if(delta<=tol)break;}
 if(z.some(v=>!Number.isFinite(v)))throw Error('Baseline solver failed.');return {points:p.map(([x,v],i)=>[x,v-z[i]*scale]),baseline:p.map(([x],i)=>[x,z[i]*scale]),iterations:used,delta,converged:delta<=tol};
};
Spectra.resample=function(p,n){if(!Number.isInteger(n)||n<3||n>20000)throw Error('Grid size must be 3–20000.');return Array.from({length:n},(_,i)=>{const x=i===n-1?p.at(-1)[0]:p[0][0]+(p.at(-1)[0]-p[0][0])*i/(n-1);return [x,this.interpolate(p,x)];});};
Spectra.integrate=function(p,lo,hi){if(!Number.isFinite(lo)||!Number.isFinite(hi)||lo>=hi||lo<p.at(-1)[0]||hi>p[0][0])throw Error('Integration range outside spectrum.');const q=[[hi,this.interpolate(p,hi)],...p.filter(v=>v[0]<hi&&v[0]>lo),[lo,this.interpolate(p,lo)]];return q.slice(1).reduce((s,v,i)=>s+(q[i][0]-v[0])*(q[i][1]+v[1])/2,0);};

Spectra.als=function(p,l=1e5,a=.01,n=20){return this.alsFit(p,l,a,n,0).points};

Spectra.validatePoints=function(p){
 if(!Array.isArray(p)||p.length<3||p.length>20000||p.some((v,i)=>!Array.isArray(v)||v.length!==2||!v.every(Number.isFinite)||Math.abs(v[0])>1e9||Math.abs(v[1])>1e100||(i&&v[0]>=p[i-1][0])))throw Error('Invalid descending spectrum.');
 return p;
};
Spectra.defaults={window:1,baseline:'none',lambda:100000,asym:.01,iterations:50,tol:.001,grid:0,normalize:false};
Spectra.workflow=function(p,s){
 this.validatePoints(p);
 if(!s||!['none','linear','als'].includes(s.baseline)||typeof s.normalize!=='boolean'||!Number.isInteger(s.grid)||s.grid<0||s.grid>20000||s.grid===1||s.grid===2||!Number.isInteger(s.window)||s.window<1||s.window>101||s.window%2!==1||!Number.isFinite(s.lambda)||s.lambda<1||s.lambda>1e9||!Number.isFinite(s.asym)||s.asym<=0||s.asym>=.5||!Number.isInteger(s.iterations)||s.iterations<1||s.iterations>100||!Number.isFinite(s.tol)||s.tol<0||s.tol>=1)throw Error('Invalid processing settings.');
 let q=s.grid?this.resample(p,s.grid):p;
 q=this.process(q,s.window,s.baseline==='linear',false);
 let fit=null;
 if(s.baseline==='als'){fit=this.alsFit(q,s.lambda,s.asym,s.iterations,s.tol);q=fit.points;}
 q=this.process(q,1,false,s.normalize);
 return {points:q,als:fit?{iterations:fit.iterations,delta:fit.delta,converged:fit.converged}:null};
};
Spectra.compatible=(a,b)=>a.modality!=='Unspecified'&&['modality','unit','intensity','conditions'].every(k=>typeof a[k]==='string'&&a[k].trim().length>0&&a[k]===b[k]);
Spectra.align=function(records,n=200){
 if(!Number.isInteger(n)||n<3||n>2000||records.length<3||records.length>50)throw Error('Use 3–50 spectra and 3–2000 grid points.');
 if(records.some(r=>!this.compatible(records[0],r)))throw Error('Modality, units and acquisition conditions must match.');
 const p=records.map(r=>this.validatePoints(r.points)),hi=Math.min(...p.map(v=>v[0][0])),lo=Math.max(...p.map(v=>v.at(-1)[0]));
 if(!(hi>lo)||p.some(v=>(hi-lo)/(v[0][0]-v.at(-1)[0])<.8))throw Error('Common coverage must be at least 80% of every spectrum.');
 const x=Array.from({length:n},(_,i)=>i===n-1?lo:hi-(hi-lo)*i/(n-1));
 return {x,matrix:p.map(v=>x.map(t=>this.interpolate(v,t)))};
};
// Symmetric Jacobi eigensolver on the sample Gram matrix. Center columns, no autoscaling.
Spectra.pca=function(matrix){
 const n=matrix.length,m=matrix[0]?.length;
 if(n<3||n>50||!m||m>2000||matrix.some(r=>r.length!==m||r.some(v=>!Number.isFinite(v))))throw Error('Invalid PCA matrix.');
 const mean=Array.from({length:m},(_,j)=>matrix.reduce((a,r)=>a+r[j],0)/n);
 const centered=matrix.map(r=>r.map((v,j)=>v-mean[j]));
 const scale=Math.max(...centered.map(r=>Math.max(...r.map(Math.abs))));
 if(!scale)throw Error('PCA undefined for identical spectra.');
 const z=centered.map(r=>r.map(v=>v/scale));
 const a=z.map(r=>z.map(t=>r.reduce((s,v,j)=>s+v*t[j],0)/(n-1)));
 const v=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 const trace=a.reduce((s,r,i)=>s+r[i],0);
 let converged=false;
 for(let sweep=0;sweep<100;sweep++){
  let max=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const b=a[i][j];max=Math.max(max,Math.abs(b));if(Math.abs(b)<=trace*1e-14)continue;
   const t=.5*Math.atan2(2*b,a[j][j]-a[i][i]),c=Math.cos(t),s=Math.sin(t),u=a[i][i],w=a[j][j];
   a[i][i]=c*c*u-2*s*c*b+s*s*w;a[j][j]=s*s*u+2*s*c*b+c*c*w;a[i][j]=a[j][i]=0;
   for(let k=0;k<n;k++){if(k!==i&&k!==j){const x=a[k][i],y=a[k][j];a[k][i]=a[i][k]=c*x-s*y;a[k][j]=a[j][k]=s*x+c*y;}const x=v[k][i],y=v[k][j];v[k][i]=c*x-s*y;v[k][j]=s*x+c*y;}
  }
  if(max<=trace*1e-12){converged=true;break;}
 }
 if(!converged)throw Error('PCA eigensolver did not converge.');
 const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>a[j][j]-a[i][i]);
 const positive=order.filter(i=>a[i][i]>trace*1e-12).slice(0,Math.min(n-1,m));
 if(!positive.length)throw Error('PCA rank zero.');
 const ev=positive.map(i=>a[i][i]*scale*scale);
 const scores=v.map(r=>positive.map(i=>r[i]*Math.sqrt(a[i][i]*(n-1))*scale));
 const loadings=positive.map(i=>Array.from({length:m},(_,j)=>z.reduce((sum,r,k)=>sum+r[j]*v[k][i],0)/Math.sqrt(a[i][i]*(n-1))));
 return {scores,loadings,explainedVariance:ev,explainedRatio:positive.map(i=>a[i][i]/trace),mean};
};
Spectra.kmeans=function(matrix,k){
 if(!Array.isArray(matrix)||matrix.length<3||matrix.length>50||!matrix[0]?.length||matrix.some(r=>r.length!==matrix[0].length||r.some(v=>!Number.isFinite(v)||Math.abs(v)>1e100))||!Number.isInteger(k)||k<2||k>=matrix.length)throw Error('Invalid clustering input or cluster count.');
 const dist=(a,b)=>a.reduce((s,v,j)=>s+(v-b[j])**2,0);
 let centers=[matrix[0].slice()];
 while(centers.length<k){let best=-1,idx=-1;matrix.forEach((r,i)=>{const d=Math.min(...centers.map(c=>dist(r,c)));if(d>best){best=d;idx=i;}});if(best===0)throw Error('Too few distinct spectra for requested clusters.');centers.push(matrix[idx].slice());}
 const initial=centers.map(r=>r.slice());let labels=[],converged=false,iterations=0;
 for(let it=0;it<300;it++){
  const next=matrix.map(r=>centers.reduce((b,c,j)=>dist(r,c)<dist(r,centers[b])?j:b,0));
  iterations=it+1;if(next.every((v,i)=>v===labels[i])){converged=true;break;}labels=next;
  centers=centers.map((c,i)=>{const group=matrix.filter((_,j)=>labels[j]===i);if(!group.length)throw Error('Empty cluster; choose fewer clusters.');return c.map((_,j)=>group.reduce((s,r)=>s+r[j],0)/group.length);});
 }
 if(!converged)throw Error('Clustering did not converge.');
 return {labels,centers,initial,iterations,inertia:matrix.reduce((s,r,i)=>s+dist(r,centers[labels[i]]),0)};
};
Spectra.validateProject=function(p){
 if(!p||p.version!=='0.5'||typeof p.name!=='string'||p.name.length>200||!Array.isArray(p.records)||p.records.length>50)throw Error('Invalid v0.5 project.');
 const ids=new Set();
 for(const r of p.records){
  if(!r||typeof r.id!=='string'||!r.id||ids.has(r.id))throw Error('Duplicate or missing record ID.');ids.add(r.id);
  for(const key of ['source','sample','replicate','replicateType','group','modality','unit','intensity','conditions','notes','role','provenance'])if(typeof r[key]!=='string'||r[key].length>1000)throw Error('Invalid metadata: '+key);
  if(!['sample','reference'].includes(r.role)||!['FTIR','Raman','UV-Vis','Other','Unspecified'].includes(r.modality)||!['independent','technical','unspecified'].includes(r.replicateType)||!r.sample.trim()||typeof r.synthetic!=='boolean'||(r.role==='reference'&&!r.provenance.trim()))throw Error('Invalid record metadata.');
  this.validatePoints(r.raw);this.workflow(r.raw,r.settings);
 }
 return p;
};
