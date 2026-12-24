"""Independent numerical checks on deterministic synthetic spectra, not experimental validation."""
import json, subprocess, time
import numpy as np
import scipy, sklearn
from scipy.signal import savgol_filter, find_peaks, peak_prominences, peak_widths
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.integrate import trapezoid
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
rng=np.random.default_rng(20271223)
def js(expr,data):
    return json.loads(subprocess.check_output(['node','-e','const s=require("./core.js");const d=JSON.parse(require("fs").readFileSync(0,"utf8"));console.log(JSON.stringify('+expr+'))'],input=json.dumps(data).encode()))
print('SciPy',scipy.__version__,'scikit-learn',sklearn.__version__,'NumPy',np.__version__)
sgerr=perr=werr=alserr=0; count=0
for n in [31,101,701]:
    x=np.arange(n)[::-1].astype(float); y=rng.normal(size=n); p=np.column_stack([x,y]).tolist()
    for w in [5,11,21]:
        a=np.array(js('s.sg(d.p,d.w)',dict(p=p,w=w)))[:,1]
        ref=savgol_filter(y,w,2,mode='interp');np.testing.assert_allclose(a,ref,atol=1e-10);sgerr=max(sgerr,max(abs(a-ref)))
    a=np.array(js('s.peakDetails(d,0)',p)); ids=find_peaks(y)[0]; prm=peak_prominences(y,ids)[0]; widths=peak_widths(y,ids)[0]
    np.testing.assert_array_equal(a[:,0],x[ids]);np.testing.assert_allclose(a[:,2],prm,atol=1e-10);np.testing.assert_allclose(a[:,3],widths,atol=1e-10)
    count+=len(ids);perr=max(perr,max(abs(a[:,2]-prm)));werr=max(werr,max(abs(a[:,3]-widths)))
for n,lam,asym in [(301,1e3,.01),(501,1e5,.03),(701,1e7,.1)]:
    t=np.linspace(0,1,n);y=.3+.15*t+.1*t*t+np.exp(-((t-.45)/.07)**2)+rng.normal(0,.003,n);p=np.column_stack([np.arange(n)[::-1],y]).tolist()
    d=diags([1,-2,1],[0,1,2],shape=(n-2,n),dtype=float,format='csc');w=np.ones(n)
    for i in range(75):
        z=spsolve(diags(w,format='csc')+lam*d.T@d,w*y);nw=np.where(y>z,asym,1-asym);delta=np.linalg.norm(nw-w)/np.linalg.norm(w);w=nw
        if delta<=.001:break
    a=js('s.alsFit(d.p,d.lam,d.asym,75,.001)',dict(p=p,lam=lam,asym=asym));err=max(abs(np.array(a['points'])[:,1]-(y-z)));alserr=max(alserr,err)
    assert a['iterations']==i+1 and a['converged']==bool(delta<=.001);np.testing.assert_allclose(np.array(a['points'])[:,1],y-z,atol=2e-7)
    print(f'ALS n={n} lambda={lam:g} p={asym}: {a["iterations"]} iterations, converged={a["converged"]}, max error {err:.3g}')
t=np.linspace(0,1,80);matrix=np.array([np.sin(t*4+i*.08)+(i//4)*np.cos(t*6)*2+rng.normal(0,.005,len(t)) for i in range(12)])
a=js('s.pca(d)',matrix.tolist());ref=PCA(svd_solver='full').fit(matrix);rank=len(a['explainedVariance']);np.testing.assert_allclose(a['explainedVariance'],ref.explained_variance_[:rank],rtol=1e-5,atol=1e-9)
np.testing.assert_allclose(a['explainedRatio'],ref.explained_variance_ratio_[:rank],atol=1e-9)
scores=np.array(a['scores']);rs=ref.transform(matrix)[:,:rank];sign=np.sign((scores*rs).sum(axis=0));np.testing.assert_allclose(scores*sign,rs,atol=1e-7);np.testing.assert_allclose(np.array(a['loadings'])*sign[:,None],ref.components_[:rank],atol=1e-6)
k=js('s.kmeans(d,3)',matrix.tolist());km=KMeans(n_clusters=3,init=np.array(k['initial']),n_init=1,algorithm='lloyd',tol=0,max_iter=300).fit(matrix)
np.testing.assert_array_equal(k['labels'],km.labels_);np.testing.assert_allclose(k['centers'],km.cluster_centers_,atol=1e-12);np.testing.assert_allclose(k['inertia'],km.inertia_,atol=1e-10)
p=[[5,0],[4,1],[2,3],[0,2]];a=js('s.integrate(d,0.5,4.5)',p);xx=np.array([.5,2,4,4.5]);yy=np.interp(xx,[0,2,4,5],[2,3,1,0]);np.testing.assert_allclose(a,trapezoid(yy,xx))
print(f'SG max error {sgerr:.3g}; {count} peaks, prominence max error {perr:.3g}, width max error {werr:.3g}; ALS max error {alserr:.3g}')
print('PCA variance max error',max(abs(np.array(js('s.pca(d)',matrix.tolist())['explainedVariance'])-ref.explained_variance_[:rank])))
print('K-means inertia absolute error',abs(k['inertia']-km.inertia_),'identical assignments; integration passed')
start=time.perf_counter();big=js('(()=>{const p=Array.from({length:20000},(_,i)=>[20000-i,Math.sin(i/100)+i/20000]);const t=performance.now();const r=s.workflow(p,{...s.defaults,window:11,baseline:"als"});return {ms:performance.now()-t,n:r.points.length,als:r.als}})()',None);assert big['n']==20000;print('20,000 point processing:',big)
print('Independent benchmark passed.')
