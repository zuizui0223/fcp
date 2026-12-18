"""Run with Python 3 and numpy on artifact 16651027407.zip from FCP #309."""
import hashlib, sys, zipfile, io, itertools
import numpy as np

data = open(sys.argv[1], 'rb').read()
assert hashlib.sha256(data).hexdigest() == 'c6f393b610ee5481a9bd8e8f5b15329b3baa2a7e58234e113c378006d8f060ff'
archive = zipfile.ZipFile(io.BytesIO(data))
def read(name):
    return np.genfromtxt(io.BytesIO(archive.read(name+'.csv')),names=True,delimiter=',')

p = read('field_genomic_site_pairs')
s = read('field_site_counts')
old = read('leave_one_site_out')
a,b = p['site1'].astype(int),p['site2'].astype(int)
sites = s['site'][s['genotypes']>0].astype(int)
assert len(p)==78 and set(zip(a,b))==set(itertools.combinations(sites,2))
assert np.array_equal(s['site'],np.arange(1,len(s)+1))
y,g,d = p['colour_gap'],p['genomic_distance'],p['log_geo']
assert np.allclose(y,abs(s['black_fraction'][a-1]-s['black_fraction'][b-1]))
assert np.allclose(d,np.log1p(p['geo_km']))
lat = (s['lat'][a-1]+s['lat'][b-1])/2
models = {'log':[d], 'quadratic':[d,d*d], 'midlat':[d,lat], 'linear_km':[p['geo_km']]}
import csv
from functools import lru_cache

names = list(models)
features = [np.column_stack([np.ones(len(y)), *terms, g]) for terms in models.values()]
all_ids = frozenset(sites)
north = sites[np.argsort(-s['lat'][sites-1])]
blocks = [frozenset(ids) for ids in np.array_split(north, 4)]

def folds(pool, task):
    if task.startswith('band'):
        return [block for block in blocks if block <= pool]
    return [frozenset(t) for t in itertools.combinations(sorted(pool), 1 if task=='one' else 2)]

@lru_cache(None)
def train_predict(train):
    use = np.isin(a,list(train)) & np.isin(b,list(train))
    assert use.sum()==len(train)*(len(train)-1)//2
    predictions = []
    for design in features:
        pair = []
        for x in (design[:,:-1],design):
            coef,_,rank,_ = np.linalg.lstsq(x[use], y[use], rcond=None)
            assert rank==x.shape[1]
            pair.append(np.clip(x@coef,0,1))
        predictions.append(pair)
    return np.array(predictions)

def losses(pool, held, task):
    train = pool-held
    assert held <= pool and train.isdisjoint(held)
    i,j = np.isin(a,list(held)),np.isin(b,list(held))
    if task in ('one','band_cross'):
        test = (i & np.isin(b,list(train))) | (j & np.isin(a,list(train)))
        assert test.sum()==len(train)*len(held)
    else:
        test = i & j
        assert test.sum()==len(held)*(len(held)-1)//2
    return ((train_predict(train)[:,:,test]-y[test])**2).mean(axis=2)

def evaluate(pool,task):
    rows = []
    for held in folds(pool,task):
        available = pool-held
        inner = np.mean([losses(available,h,task) for h in folds(available,task)],axis=0)
        k,l = inner.argmin(axis=0)
        out = losses(pool,held,task)
        if task=='one' and pool==all_ids:
            ref = old[old['held_site']==next(iter(held))]
            np.testing.assert_allclose(out[0],[ref['geography_mse'][0],ref['geography_genome_mse'][0]],rtol=0,atol=1e-12)
        rows.append([task, ' '.join(map(str,sorted(held))), names[k],names[l],
                     out[k,0],out[k,1],out[l,1],*inner.ravel()])
    return rows

with open('folds.csv','w',newline='') as f:
    w = csv.writer(f,lineterminator='\n')
    w.writerow(['task','held','geo_choice','aug_choice','base','matched','retuned']+
               ['inner_'+name+suffix for name in names for suffix in ('','_genomic')])
    for task in ['one','two','band_cross','band_within']:
        rows = evaluate(all_ids,task)
        w.writerows(rows)
        baseline,matched,retuned = np.array([r[4:7] for r in rows]).T
        for label,z in [('matched',matched),('retuned',retuned)]:
            print(task,label,len(rows),sum(z<baseline),baseline.mean(),z.mean(),100*(1-z.mean()/baseline.mean()))
for site in sorted(sites):
    rows = evaluate(all_ids-{site},'one')
    base,added = np.mean([r[4:6] for r in rows],axis=0)
    print('delete',site,100*(1-added/base))

# Same pair and same geographic form. Select without either site.
# Restore one endpoint's other edges and refit, never the scored edge.
with open('paired.csv','w',newline='') as f:
    w = csv.writer(f,lineterminator='\n')
    w.writerow(['a','b','model','neither_geo','neither_aug','one_geo','one_aug'])
    paired = []
    for t,(u,v) in enumerate(zip(a,b)):
        train = all_ids-{u,v}
        k = np.mean([losses(train,h,'two') for h in folds(train,'two')],axis=0)[:,0].argmin()
        def pair_error(ids):
            assert not {u,v} <= ids
            return (train_predict(ids)[k,:,t]-y[t])**2
        e = [*pair_error(train),*((pair_error(train|{u})+pair_error(train|{v}))/2)]
        paired.append(e)
        w.writerow([u,v,names[k],*e])
m = np.mean(paired,axis=0)
np.testing.assert_allclose(m[:2],np.mean([r[4:6] for r in evaluate(all_ids,'two')],axis=0))
for label,(base,aug) in zip(['neither','one_known'],m.reshape(2,2)):
    print('paired',label,base,aug,100*(1-aug/base))
