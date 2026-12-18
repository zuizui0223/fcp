"""python test.py cells.csv parent_pairs.csv outdir"""
import sys, numpy as np, pandas as pd
from pathlib import Path
from pyproj import Transformer,Geod

cells=pd.read_csv(sys.argv[1])
old=pd.read_csv(sys.argv[2])
dest=Path(sys.argv[3])
dest.mkdir(exist_ok=True,parents=True)
assert not cells.duplicated(['species','month','ix','iy']).any()
tr=Transformer.from_crs(6933,4326,always_xy=True)
geod=Geod(ellps="WGS84")
cells['lon'],cells['lat']=tr.transform((cells.ix.to_numpy()+.5)*1e5,(cells.iy.to_numpy()+.5)*1e5)
rows=[];pairs=[];edges=[]
for (sp,mo),h in cells.groupby(['species','month']):
    n=len(h)
    u,v=np.triu_indices(n,1)
    lon,lat=h.lon.to_numpy(),h.lat.to_numpy()
    km=geod.inv(lon[u],lat[u],lon[v],lat[v])[2]/1000
    keys=list(zip(h.ix,h.iy))
    recs=[[sp,mo,*keys[i],*keys[j]] for i,j in zip(u,v)]
    ok=n>=5 and (km<=250).sum()>=3 and km.max()>250
    if ok:
        # Local tangent coordinates from unit-sphere vectors at the centroid.
        l,b=np.radians([lon,lat])
        xyz=np.column_stack([np.cos(l)*np.cos(b),np.sin(l)*np.cos(b),np.sin(b)])
        z=xyz.mean(0);z/=np.linalg.norm(z)
        east=np.cross([0,0,1],z);east/=np.linalg.norm(east)
        X=xyz@np.column_stack([east,np.cross(z,east)])
        X-=X.mean(0)
        Q,R=np.linalg.qr(X)
        ok=np.linalg.cond(R)<1e10
        if not ok:print("rank deficient",sp,mo)
    if ok:
        H=Q@Q.T
        M=np.eye(n)-np.ones((n,n))/n-H
        assert np.max(abs(M@X))<1e-10
        idx=np.where(km<=250)[0]
        W=M[u[idx]]-M[v[idx]]
        norms=np.linalg.norm(W,axis=1)
        assert min(norms)>1e-7
        W/=norms[:,None]
    for kind,prefix in [('categorical','cat_'),('continuous','pal_')]:
        cols=[c[:-2] for c in cells if c.startswith(prefix) and c.endswith('_0')]
        assert len(cols)>1
        A,B=[h[[c+'_'+str(t) for c in cols]].to_numpy() for t in range(2)]
        cross=((A[u]-A[v])*(B[u]-B[v])).sum(1)/2
        for r,x in zip(recs,cross):r.append(x)
        if not ok:continue
        G=np.zeros((n,n));G[u,v]=G[v,u]=cross
        assert abs(-np.trace(H@G)-(H@A*B).sum())<1e-9
        a,b=W@A,W@B
        c=(a*b).sum(1)
        assert np.allclose(c,-np.diag(W@G@W.T),atol=1e-10)
        early=(a*a).sum(1);late=(b*b).sum(1)
        top=early>=early.max()-1e-12
        score=c[top].mean()
        extra=score-c[~top].mean() if not top.all() else 0.
        late_extra=late[top].mean()-late[~top].mean() if not top.all() else 0.
        rows.append([sp,mo,kind,n,len(idx),km.max(),(Q.T@A*(Q.T@B)).sum()/2,(M@A*B).sum()/(n-3),c.mean(),score,extra,late_extra,top.all(),early.max(),min(norms),np.linalg.cond(R)])
        for j in np.flatnonzero(top):
            k=idx[j]
            edges.append([sp,mo,kind,*keys[u[k]],*keys[v[k]],km[k],early[j],late[j],c[j],top.all()])
    pairs.extend(recs)
keys='species month x1 y1 x2 y2'.split()
new=pd.DataFrame(pairs,columns=keys+['categorical','continuous'])
m=new.merge(old,on=keys,validate='1:1',suffixes=('','_old'))
err=max(abs(m[k]-m[k+'_old']).max() for k in ['categorical','continuous'])
assert len(m)==len(new)==len(old)==10647 and err<1e-10
print('parent max error',err)
t=pd.DataFrame(rows,columns='species month kind cells near span gradient residual local top excess late_excess tied early_max min_norm condition'.split())
pd.DataFrame(edges,columns='species month kind x1 y1 x2 y2 km early_sq late_sq cross tied_all'.split()).to_csv(dest/'top.csv',index=False)
t.to_csv(dest/'months.csv',index=False)
t['grad_minus_resid']=t.gradient-t.residual
t['grad_minus_local']=t.gradient-t.local
metrics='gradient residual local top excess late_excess grad_minus_resid grad_minus_local'.split()
res=[]
for subset,q in [('main',t),('wide',t[t.span>500]),('six',t[t.cells>=6]),('stable',t[(t.min_norm>=.5)&(t.condition<=5)&(t.span<=3000)]),('informative',t[~t.tied])]:
    for kind,h in q.groupby('kind'):
        s=h.groupby('species')[metrics].mean()
        if subset=='main':s.to_csv(dest/(kind+'.csv'))
        genus=s.index.str.split().str[0]
        totals=s.groupby(genus).sum().to_numpy()
        sizes=s.groupby(genus).size().to_numpy()
        rng=np.random.default_rng(20261218)
        draws=rng.integers(len(sizes),size=(4999,len(sizes)))
        boot=totals[draws].sum(1)/sizes[draws].sum(1)[:,None]
        bounds=np.quantile(boot,[.025/16,1-.025/16],axis=0)
        for i,k in enumerate(metrics):
            res.append([subset,kind,k,len(h),len(s),len(sizes),s[k].mean(),*bounds[:,i],(s[k]>1e-12).sum(),(s[k]<-1e-12).sum()])
summary=pd.DataFrame(res,columns='subset kind metric months species genera mean low high positive negative'.split())
summary.to_csv(dest/'summary.csv',index=False)
print(summary[summary.subset=='main'].to_string(index=False))
