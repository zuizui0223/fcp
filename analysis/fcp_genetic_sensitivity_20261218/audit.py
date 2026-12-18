"""python audit.py artifact.zip raw.csv. Run beside field.py and nested.py."""
import collections, contextlib, io, sys, csv, hashlib
import numpy as np
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, fcluster
import tempfile,os
sys.argv[1]=os.path.abspath(sys.argv[1])
with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
    cwd=os.getcwd()
    try:
        os.chdir(tmp)
        import field as f
        import nested as n
    finally:
        os.chdir(cwd)

data=open(sys.argv[2],'rb').read()
assert hashlib.sha256(data).hexdigest()=='54a5fd389e3bd1850adf7cdab2089768ed1d3de6effba1dac09503e3aa45ecba'
rows=list(csv.DictReader(io.StringIO(data.decode())))
xy=np.array([(float(r['latitude']),float(r['longitude'])) for r in rows])
counts=np.array([(int(r['black']),int(r['yellow'])) for r in rows])
freq=collections.Counter(map(tuple,xy))
phi,lam=np.radians(xy.T)
h=np.sin(np.subtract.outer(phi,phi)/2)**2+np.outer(np.cos(phi),np.cos(phi))*np.sin(np.subtract.outer(lam,lam)/2)**2
groups=fcluster(linkage(squareform(12742*np.arcsin(np.sqrt(h))),method='single'),5,criterion='distance')
exclude=[]
with open('coordinates.csv','w',newline='') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow(['group','rows','repeated_rows','repeated_observation_ids'])
    for group in sorted(set(groups)):
        ids=np.flatnonzero(groups==group)
        lat,lon=xy[ids].mean(axis=0)
        t,=np.flatnonzero((abs(f.lat-lat)<1e-7)&(abs(f.lon-lon)<1e-7))
        assert list(counts[ids].sum(axis=0))==[f.s['black'][t],f.s['yellow'][t]]
        repeated=[rows[i]['observation'] for i in ids if freq[tuple(xy[i])]>1]
        w.writerow([t+1,len(ids),len(repeated),' '.join(repeated)])
        if repeated: exclude.append(int(t))
assert len(set(groups))==37
print('rows, repeated coordinates, affected rows, affected groups',len(rows),sum(k>1 for k in freq.values()),sum(k for k in freq.values() if k>1),sorted(i+1 for i in exclude))
for label,skip in [('omit5',[4]),('omit_all',exclude)]:
    src,dst=[np.setdiff1d(pool,skip) for pool in (f.src,f.dst)]
    for tr,te in [(src,dst),(dst,src)]:
        pred,near,mid,slope=f.fit(tr,te)
        print(label,len(tr),len(te),'mean nearest latitude MSE',np.mean((pred-f.y[te,None])**2,axis=0),'midpoint',mid)
    if label=='omit_all':
        for task in ['one','two']:
            test=n.evaluate(frozenset(src+1),task)
            base,added=np.mean([r[4:6] for r in test],axis=0)
            print(task,len(test),base,added,100*(1-added/base))
