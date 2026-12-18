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
print('model,subset,holdout,folds,wins,baseline_mse,added_mse,gain_pct')
def compare(model, subset, ids, both=False, quiet=False):
    eligible = np.isin(a,ids)&np.isin(b,ids)
    X = np.column_stack([np.ones(len(d)),*models[model],g])
    errors = []
    for held in itertools.combinations(ids,2 if both else 1):
        i,j = np.isin(a,held),np.isin(b,held)
        train = eligible & ~(i|j)
        test = eligible & ((i&j) if both else (i|j))
        assert train.sum()==(len(ids)-len(held))*(len(ids)-len(held)-1)//2
        assert test.sum()==(1 if both else len(ids)-1)
        row = []
        for x in (X[:,:-1],X):
            coef,_,rank,_ = np.linalg.lstsq(x[train],y[train],rcond=None)
            assert rank==x.shape[1]
            row.append(np.mean((y[test]-np.clip(x[test]@coef,0,1))**2))
        errors.append(row)
    e = np.array(errors)
    if model=='log' and subset=='all' and not both:
        assert np.array_equal(old['held_site'],ids)
        np.testing.assert_allclose(e,np.column_stack([old['geography_mse'],old['geography_genome_mse']]),atol=1e-12,rtol=0)
    m,n = e.mean(axis=0)
    if quiet:
        return 100*(1-n/m) if m>0 else np.nan
    print(model,subset,len(held),len(e),sum(e[:,0]>e[:,1]),round(m,8),round(n,8),round(100*(1-n/m),3),sep=',')

for model in models:
    for both in [False,True]:
        compare(model,'all',sites,both)
for site in sites:
    compare('log','omit_'+str(site),sites[sites!=site])
compare('log','genotypes_ge2',sites[s['genotypes'][sites-1]>=2])
compare('log','omit_north3',sites[~np.isin(sites,[7,8,9])])

# Descriptive support diagnostics, no permutation inference.
gains = np.array([compare('log','subset',ids,quiet=True) for ids in itertools.combinations(sites,8)])
print('n8 subsets, negative, undefined, quantiles (0.25,0.50,0.75)',len(gains),sum(gains<0),np.isnan(gains).sum(),np.nanquantile(gains,[.25,.5,.75]),file=sys.stderr)
# Wang et al., Annals of Botany Table 3. Algebraic sensitivity only.
for label,geo_gen,geo_col,gen_col in [('all37',.51,.29,.29),('France32',.35,.13,.20),('Spain5',-.36,.64,.10)]:
    def partial(a,b,c):
        return (c-a*b)/np.sqrt((1-a*a)*(1-b*b))
    corners = [partial(geo_gen+i,geo_col+j,gen_col+k) for i,j,k in itertools.product([-.005,.005],repeat=3)]
    print(label,partial(geo_gen,geo_col,gen_col),min(corners),max(corners),file=sys.stderr)
