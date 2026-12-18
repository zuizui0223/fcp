"""Run with Python 3 and numpy on artifact 16651027407.zip from FCP #309."""
import hashlib, sys, zipfile, io, itertools
import numpy as np

data = open(sys.argv[1], 'rb').read()
assert hashlib.sha256(data).hexdigest() == 'c6f393b610ee5481a9bd8e8f5b15329b3baa2a7e58234e113c378006d8f060ff'
archive = zipfile.ZipFile(io.BytesIO(data))
def read(name):
    return np.genfromtxt(io.BytesIO(archive.read(name+'.csv')),names=True,delimiter=',')

from scipy.optimize import least_squares
from scipy.special import expit
import csv

s = read('field_site_counts')
lat,lon,y = s['lat'],s['lon'],s['black_fraction']
size = s['black']+s['yellow']
np.testing.assert_allclose(y,s['black']/size)
src = np.flatnonzero(s['genotypes']>0)
dst = np.flatnonzero(s['genotypes']==0)
assert (len(src),len(dst))==(13,24)
phi,lam=np.radians([lat,lon])
h=np.sin(np.subtract.outer(phi,phi)/2)**2+np.outer(np.cos(phi),np.cos(phi))*np.sin(np.subtract.outer(lam,lam)/2)**2
km=12742*np.arcsin(np.sqrt(h))
p=read('field_genomic_site_pairs')
a,b=p['site1'].astype(int)-1,p['site2'].astype(int)-1
np.testing.assert_allclose(km[a,b],p['geo_km'],rtol=.001)

def fit(tr,te):
    assert not set(tr)&set(te)
    def resid(w):
        return expit(w[0]+w[1]*(lat[tr]-31))-y[tr]
    fits=[least_squares(resid,[0,k],bounds=(-100,100)) for k in (-1,0,1)]
    best=min(fits,key=lambda f:f.cost)
    assert best.success
    u,v=best.x
    closest=tr[km[np.ix_(te,tr)].argmin(axis=1)]
    pred=np.column_stack([np.full(len(te),y[tr].mean()), y[closest],expit(u+v*(lat[te]-31))])
    return pred,closest,31-u/v,v

def edges(ids):
    return ids[np.array(list(itertools.combinations(range(len(ids)),2)))].T

def pairpred(tr,te,pred):
    i,j=edges(tr)
    m,n=edges(te)
    diff=abs(y[i]-y[j])
    truth=abs(y[m]-y[n])
    out=[]
    for d in (km,np.log1p(km)):
        coef=np.polyfit(d[i,j],diff,1)
        out.append(np.clip(np.polyval(coef,d[m,n]),0,1))
    for col in pred[:,1:].T:
        out.append(abs(np.subtract.outer(col,col))[np.triu_indices(len(te),1)])
    return ((np.array(out)-truth)**2).mean(axis=1)

with open('field_predictions.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('split site n observed mean nearest latitude nearest_id km support'.split())
    for label,tr,te in [('transfer',src,dst),('reverse',dst,src)]:
        pred,near,mid,slope=fit(tr,te)
        err=(pred-y[te,None])**2
        support=(lat[te]>=min(lat[tr]))&(lat[te]<=max(lat[tr]))
        print(label,'midpoint slope',mid,slope,'pairs km log nearest latitude',pairpred(tr,te,pred))
        for name,mask in [('all',size[te]>0),('inside',support),('outside',~support),('n20',size[te]>=20)]:
            if mask.any():
                print(name,mask.sum(),'MSE mean nearest latitude',err[mask].mean(axis=0))
        for k,t in enumerate(te):
            w.writerow([label,t+1,size[t],y[t],*pred[k],near[k]+1,km[t,near[k]],int(support[k])])
        print('largest error site, share',te[err[:,2].argmax()]+1,err[:,2].max()/err[:,2].sum())
        print('MAE',abs(pred-y[te,None]).mean(axis=0))
        print('MSE weighted',np.average(err,weights=size[te],axis=0))
        if label=='transfer':
            print('training deletion latitude MSE', [round(np.mean((fit(tr[tr!=t],te)[0][:,2]-y[te])**2),5) for t in tr])
    for radius in [0,50,100,200]:
        errors=[]
        for t in range(len(s)):
            tr=np.flatnonzero(km[t]>radius)
            pred,near,mid,slope=fit(tr,np.array([t]))
            errors.append((pred[0]-y[t])**2)
            w.writerow(['buffer'+str(radius),t+1,size[t],y[t],*pred[0],near[0]+1,km[t,near[0]],int(min(lat[tr])<=lat[t]<=max(lat[tr]))])
        print('buffer',radius,'MSE',np.mean(errors,axis=0))
