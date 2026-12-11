#!/usr/bin/env python3
"""Source-locked common-anchor climate-analogue comparison, #306 -> #305."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

SHA306='2068f8908551f22edc5a0d3fb7f426cbbf0f48f74e6d69164b5ef21bcb55244f'
SHA305='82c34776d26f64b2dc36b107cb2de1b637fe89cd1c3397d976d8df1412560590'
KEY=['species','month','x1','y1','x2','y2']
K=['categorical','continuous']
V=K+[k+'_opportunity' for k in K]
CAL_T,CAL_M=1.,.20
BOOT,SEED=4999,20261211

def load(p,sha,name):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(name))

def compare(t):
    a=[];triples=[]
    for (sp,mo),g in t.groupby(['species','month'],sort=True):
        # Expand undirected edges to both potential anchor orientations.
        parts=[]
        for i,j in [(1,2),(2,1)]:
            h=g[['pair_id','far','distance_km',*V,f'x{i}',f'y{i}',f'x{j}',f'y{j}',f'thermal{j}',f'moisture{j}']].copy()
            h.columns=['pair_id','far','distance_km',*V,'ax','ay','tx','ty','T','M']
            parts.append(h)
        for (ax,ay),h in pd.concat(parts).groupby(['ax','ay'],sort=True):
            near=h[h.far.eq(0)];far=h[h.far.eq(1)]
            if near.empty or far.empty:continue
            p=near.merge(far,how='cross',suffixes=('_near','_far'))
            dt=(p.T_far-p.T_near).abs();dm=(p.M_far-p.M_near).abs()
            ok=(dt<=CAL_T+1e-12)&(dm<=CAL_M+1e-12)
            if not ok.any():continue
            p['T_gap']=dt;p['M_gap']=dm
            r={'species':sp,'month':int(mo),'ax':int(ax),'ay':int(ay),'n_all':len(p),'n_match':int(ok.sum())}
            cols=[c+'_'+b for b in ['near','far'] for c in ['distance_km',*V]]+['T_gap','M_gap']
            for c in cols:
                r[c+'_all']=float(p[c].mean());r[c]=float(p.loc[ok,c].mean())
            a.append(r)
            x=p.loc[ok,['pair_id_near','pair_id_far','T_gap','M_gap']].copy()
            x['species']=sp;x['month']=int(mo);x['ax']=int(ax);x['ay']=int(ay)
            triples.append(x)
    assert a,'No climate-analogue support'
    return pd.DataFrame(a),pd.concat(triples,ignore_index=True)

def summarize(a,tr):
    fields=[c for c in a if c not in ['species','month','ax','ay','n_all','n_match']]
    r=a.groupby(['species','month'],sort=True)[fields].mean().groupby('species',sort=True).mean().reset_index()
    r['genus']=r.species.str.split().str[0]
    for k in K:
        r[k+'_delta']=r[k+'_far']-r[k+'_near']
        r[k+'_delta_all']=r[k+'_far_all']-r[k+'_near_all']
        r[k+'_total_A']=(r[k+'_opportunity_far']+r[k+'_opportunity_near'])/2
    r['norm_support']=np.logical_and.reduce([r[k+'_total_A'].ge(.01) for k in K])
    for k in K:
        s=r.loc[r.norm_support];A=2*s[k+'_total_A'];f=s[k+'_opportunity_far']/A
        r.loc[r.norm_support,k+'_excess']=(s[k+'_far']-f*(s[k+'_near']+s[k+'_far']))/A
    e=r[r.norm_support]
    def boot(t,col):
        n=len(t);g=t.genus.nunique()
        o={'taxa':n,'genera':int(g),'estimate':float(t[col].mean()) if n else None,'interval':None}
        if n<100 or g<40:return o|{'status':'insufficient_support'}
        gs=t.groupby('genus',sort=True)[col].agg(['sum','size']);ix=np.random.default_rng(SEED).integers(0,g,size=(BOOT,g))
        d=gs['sum'].to_numpy()[ix].sum(1)/gs['size'].to_numpy()[ix].sum(1)
        return o|{'status':'estimable_exploratory','interval':np.quantile(d,[.00625,.99375]).tolist()}
    out={'source_species':376,'source_pairs':4979,'source_species_months':516,'matched_species':len(r),'matched_genera':int(r.genus.nunique()),'matched_species_months':int(a[['species','month']].drop_duplicates().shape[0]),'matched_anchors':len(a),'matched_triples':len(tr),'distinct_source_pairs':int(pd.unique(tr[['pair_id_near','pair_id_far']].to_numpy().ravel()).size),'normalized_common_species':len(e),'normalized_common_genera':int(e.genus.nunique()),'caliper_T_C':CAL_T,'caliper_M_log':CAL_M,'balance':{k:float(r[k].mean()) for k in ['T_gap','T_gap_all','M_gap','M_gap_all','distance_km_near','distance_km_far']},'effects':{}}
    for k in K:
        out['effects'][k]={'near':float(r[k+'_near'].mean()),'far':float(r[k+'_far'].mean()),'same_anchor_unrestricted_difference':float(r[k+'_delta_all'].mean()),'absolute':boot(r,k+'_delta'),'normalized':boot(e,k+'_excess')}
    return r,out

def main():
    p=argparse.ArgumentParser();p.add_argument('--parent',type=Path,required=True);p.add_argument('--distance',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args()
    t=load(args.parent,SHA306,'matched_climate_pairs.csv');d=load(args.distance,SHA305,'parent_pair_opportunity.csv')
    assert len(t)==4979 and t.species.nunique()==376 and len(t[['species','month']].drop_duplicates())==516
    assert len(d)==10647 and d.species.nunique()==1332
    assert not t.duplicated(KEY).any() and not d.duplicated(KEY).any()
    j=t.merge(d,on=KEY,validate='one_to_one',suffixes=('','_parent'))
    assert len(j)==len(t)
    err=max(float((j[c]-j[c+'_parent']).abs().max()) for c in ['weight',*V]);assert err<1e-12
    assert np.array_equal(t.far.to_numpy(),(t.distance_km>250).astype(int).to_numpy())
    assert np.isfinite(t[['thermal1','thermal2','moisture1','moisture2',*V]].to_numpy()).all()
    t=t.sort_values(KEY).reset_index(drop=True);t['pair_id']=np.arange(len(t))
    a,tr=compare(t);r,out=summarize(a,tr)
    assert (tr.T_gap<=CAL_T+1e-12).all() and (tr.M_gap<=CAL_M+1e-12).all()
    assert len(tr)==int(a.n_match.sum())
    out.update(parent_sha256=SHA306,distance_sha256=SHA305,source_pair_replay_max_error=err,scope='Same-source exploratory anchor-climate matching; no new raw-photo or climate extraction, no causal or genetic inference. All admissible triples, equal anchor/month/species weights. Same-anchor unrestricted means descriptive. Four family-adjusted contrasts, no threshold search.')
    args.out.mkdir(parents=True,exist_ok=True)
    a.to_csv(args.out/'matched_anchors.csv',index=False);tr.to_csv(args.out/'matched_triples.csv',index=False);r.to_csv(args.out/'species_results.csv',index=False)
    (args.out/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
