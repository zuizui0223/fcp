#!/usr/bin/env python3
"""250-km colour spatial structure: conditional climate-associated components.

All source photos retained in roster; all classifiable, climate-complete
photos used without observer splits. Photo pairs are descriptive units
within species, not independent replicates for inference.
"""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

from fcp_full4475_hypothesis_census_20261021 import (
    SOURCE_SHA,BIO_ARCHIVE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,
    PHOTO_LABELS,load_original,sample_climate,all_coords_ok,distance_km,
)

SEED=20261129
BOOT=3999
FAMILY=6
BIO=["BIO1","BIO5","BIO12","BIO14"]
# Fixed full-source climate scales from run 45971197518.
CLIMATE_SD=np.array([6.061166974482265,5.279546764748251,
                     .5671753802676377,1.1851403193177763])
LAND_SHA="a3398a827f9d8b5a3478c3096f94d15752d858cfd95c62be2fa4e48c0b45adf4"
MIN_PHOTOS=30
MIN_PAIRS=100
MIN_UNIQUE=.05
BIN_WIDTH=.10

def parent_ids(path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==LAND_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="species_climate_colour_landscape.csv.gz"]
        assert len(names)==1
        d=pd.read_csv(io.BytesIO(z.read(names[0])),compression="gzip")
    assert len(d)==4475 and d.inat_taxon_id.is_unique
    assert d.source_n.sum()==447500 and d.classifiable_n.sum()==227107
    required=[f"{k}_{r}" for r in (50,250)
              for k in ("thermal_partition","moisture_partition","colour_partition")]
    x=d.loc[(d.env_n>=20)&(d.env_cells>=5)&(d.colour_valid_n>=20)&d.repeated5.eq(True)].dropna(subset=required)
    assert len(x)==1258
    return set(x.inat_taxon_id.astype(int))

def demean(a,groups):
    a=np.asarray(a,float)
    cnt=np.bincount(groups)
    s=np.zeros((len(cnt),a.shape[1]))
    np.add.at(s,groups,a)
    return a-s[groups]/cnt[groups,None]

def regress(E,Y,logdist,groups):
    """Residualize on distance x season strata and within-bin log distance."""
    if len(E)<MIN_PAIRS:
        return {"status":"insufficient_pair_support"}
    sd=E.std(axis=0)
    if np.any(sd<=1e-8):
        return {"status":"constant_climate_distance"}
    E=(E-E.mean(axis=0))/sd
    a=demean(np.column_stack([E,Y,logdist]),groups)
    x=a[:,:2];y=a[:,2:4];g=a[:,4:5]
    if float((g*g).sum())>1e-12:
        x=x-g@(g.T@x)/float((g*g).sum())
        y=y-g@(g.T@y)/float((g*g).sum())
    unique=[]
    for j in range(2):
        target=x[:,j];other=x[:,1-j]
        den=float(other@other)
        residual=target-other*(float(other@target)/den) if den>1e-12 else target
        unique.append(float(np.mean(residual**2)))
    if min(unique)<MIN_UNIQUE or np.linalg.matrix_rank(x)!=2:
        return {"status":"low_unique_climate_distance_variation",
                "thermal_unique_fraction":unique[0],"moisture_unique_fraction":unique[1]}
    beta=np.linalg.lstsq(x,y,rcond=None)[0]
    assert np.isfinite(beta).all()
    return {"status":"estimable","thermal_unique_fraction":unique[0],"moisture_unique_fraction":unique[1],
            "thermal_pair_sd":float(sd[0]),"moisture_pair_sd":float(sd[1]),
            "categorical_thermal":float(beta[0,0]),"categorical_moisture":float(beta[1,0]),
            "continuous_thermal":float(beta[0,1]),"continuous_moisture":float(beta[1,1])}

def one(g):
    out={"source_classifiable":len(g),"climate_complete_n":0,"pair_n":0,"strata_n":0,
         "status":"insufficient_climate_complete_photos"}
    valid=all_coords_ok(g)&g.date.notna().to_numpy()&np.isfinite(g[BIO].to_numpy(float)).all(axis=1)
    g=g.loc[valid].reset_index(drop=True)
    out["climate_complete_n"]=len(g)
    if len(g)<MIN_PHOTOS:
        return out
    if (g.morph.value_counts()>=5).sum()<2:
        out["status"]="fewer_than_two_repeated_colour_categories"
        return out
    cell=np.column_stack([np.floor((90-g.latitude.to_numpy(float))*6),
                          np.floor((g.longitude.to_numpy(float)+180)*6)])
    cells,inv=np.unique(cell,axis=0,return_inverse=True)
    out["climate_cells"]=len(cells)
    if len(cells)<5:
        out["status"]="insufficient_climate_cells"
        return out
    u,v=np.triu_indices(len(g),1)
    # Different raster cells, and no pair from the same known observation.
    # Keep all photographers, including multiple photographs from an observer.
    obs=g.observation_id.to_numpy()
    distinct=(inv[u]!=inv[v])&~(pd.notna(obs[u])&pd.notna(obs[v])&(obs[u]==obs[v]))
    u,v=u[distinct],v[distinct]
    km=distance_km(g.latitude.to_numpy(float),g.longitude.to_numpy(float),u,v)
    logdist=np.log1p(km)
    month=g.date.dt.month.to_numpy(int)
    md=np.abs(month[u]-month[v]);md=np.minimum(md,12-md)
    season=np.select([md==0,md==1,md<=3],[0,1,2],default=3)
    strata=np.floor(logdist/BIN_WIDTH).astype(int)*4+season
    _,groups=np.unique(strata,return_inverse=True)
    keep=np.bincount(groups)[groups]>=3
    u,v=u[keep],v[keep]
    logdist=logdist[keep]
    _,groups=np.unique(groups[keep],return_inverse=True)
    out.update(pair_n=len(u),strata_n=len(np.unique(groups)),
               participating_photos=len(np.unique(np.r_[u,v])))
    if len(u)<MIN_PAIRS or out["participating_photos"]<20 or out["strata_n"]<2:
        out["status"]="insufficient_matched_pair_support"
        return out
    env=g[BIO].to_numpy(float)
    assert (env[:,2:]>=0).all()
    env[:,2:]=np.log1p(env[:,2:])
    env=env/CLIMATE_SD
    de=env[u]-env[v]
    E=np.column_stack([np.sqrt(np.mean(de[:,:2]**2,axis=1)),np.sqrt(np.mean(de[:,2:]**2,axis=1))])
    labels=pd.Categorical(g.morph,categories=PHOTO_LABELS).codes
    p=np.stack(g.palette_norm9.to_numpy())
    assert (labels>=0).all() and np.allclose(p.sum(axis=1),1)
    q=np.sqrt(p)
    Y=np.column_stack([(labels[u]!=labels[v]).astype(float),.5*np.sum((q[u]-q[v])**2,axis=1)])
    out.update(regress(E,Y,logdist,groups))
    if out["status"]=="estimable":
        # Exact decomposition on the same supported pair graph, not on
        # the earlier all-geographic-pairs sample.
        out.update(decompose_250(E,Y,logdist,out))
    return out


PAIR_SHA="ceceba8900078ad2dc83c8f36ce3bbe938d164fafc33d5bfe397508a1fe0ce8b"
PAIR_ARTIFACT=15316325215
RADIUS=250
MIN_RADIUS_PAIRS=15
COMPONENTS=("observed","thermal","moisture","remaining")
OUTCOMES=("categorical","continuous")
COLUMNS=[f"{t}_{c}_250" for t in OUTCOMES for c in COMPONENTS]

def decompose_250(E,Y,logdist,fit):
    near=logdist<=np.log1p(RADIUS)
    record={"pair_near250":int(near.sum()),"pair_far250":int((~near).sum()),
            "decomposition_status":"insufficient_near_far_support"}
    if min(record["pair_near250"],record["pair_far250"])<MIN_RADIUS_PAIRS:
        return record
    Z=(E-E.mean(axis=0))/E.std(axis=0)
    delta=Z.mean(axis=0)-Z[near].mean(axis=0)
    obs=Y.mean(axis=0)-Y[near].mean(axis=0)
    record["thermal_distance_contrast_sd"]=float(delta[0])
    record["moisture_distance_contrast_sd"]=float(delta[1])
    for i,t in enumerate(OUTCOMES):
        thermal=fit[t+"_thermal"]*delta[0]
        moisture=fit[t+"_moisture"]*delta[1]
        vals=(obs[i],thermal,moisture,obs[i]-thermal-moisture)
        assert np.isclose(vals[0],sum(vals[1:]),atol=1e-12,rtol=0)
        record.update({f"{t}_{k}_250":float(v) for k,v in zip(COMPONENTS,vals)})
    record["decomposition_status"]="estimable"
    return record

def check_prior(d,path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==PAIR_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="species_pair_climate_association.csv.gz"]
        assert len(names)==1
        old=pd.read_csv(io.BytesIO(z.read(names[0])),compression="gzip")
    assert len(old)==TOTAL_TAXA and old.inat_taxon_id.is_unique
    old=old.set_index("inat_taxon_id").reindex(d.inat_taxon_id)
    assert old.status.to_numpy().tolist()==d.status.to_numpy().tolist()
    assert np.array_equal(old.pair_n.to_numpy(),d.pair_n.to_numpy())
    ok=d.status.eq("estimable").to_numpy()
    assert ok.sum()==2039
    cols=["categorical_thermal","categorical_moisture","continuous_thermal","continuous_moisture"]
    error=np.max(np.abs(old.loc[ok,cols].to_numpy(float)-d.loc[ok,cols].to_numpy(float)))
    assert error<1e-9, error
    return float(error)

def summary(d,seed):
    q=d.loc[d.decomposition_status.eq("estimable")].copy()
    n=len(q);G=q.genus.nunique()
    if n<50 or G<30:
        return {"status":"insufficient_taxa","n":n,"genera":int(G)}
    vals=q[COLUMNS].to_numpy(float)
    assert np.isfinite(vals).all()
    for i in (0,4):
        assert np.allclose(vals[:,i],vals[:,i+1:i+4].sum(axis=1),atol=1e-12)
    codes,_=pd.factorize(q.genus,sort=True)
    sums=np.zeros((G,len(COLUMNS)))
    np.add.at(sums,codes,vals)
    counts=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(seed)
    draws=[]
    for _ in range(3999):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@counts))
    draws=np.asarray(draws)
    ci=np.quantile(draws,[.025,.975],axis=0)
    sim=np.quantile(draws,[.025/8,1-.025/8],axis=0)
    return {"status":"estimable","n":n,"genera":int(G),
            "near_pair_instances_not_independent":int(q.pair_near250.sum()),
            "far_pair_instances_not_independent":int(q.pair_far250.sum()),
            "mean_thermal_distance_contrast_sd":float(q.thermal_distance_contrast_sd.mean()),
            "mean_moisture_distance_contrast_sd":float(q.moisture_distance_contrast_sd.mean()),
            "effects":{k:{"species_equal_mean":float(vals[:,i].mean()),
                          "genus_ci95":ci[:,i].tolist(),
                          "bonferroni8_approx95":sim[:,i].tolist()}
                       for i,k in enumerate(COLUMNS)}}

def selftest():
    # An exactly known additive response with unequal environmental
    # distances inside versus outside the radius.
    E=np.array([[0.,1.],[1.,2.],[3.,2.],[4.,5.]])
    Z=(E-E.mean(axis=0))/E.std(axis=0)
    Y=Z@np.array([[.1,.2],[.3,.4]])
    km=np.array([10.,100.,300.,500.])
    E=np.repeat(E,20,axis=0);Y=np.repeat(Y,20,axis=0);km=np.repeat(km,20)
    fit=dict(categorical_thermal=.1,categorical_moisture=.3,
             continuous_thermal=.2,continuous_moisture=.4)
    d=decompose_250(E,Y,np.log1p(km),fit)
    assert d["decomposition_status"]=="estimable"
    assert abs(d["categorical_remaining_250"])<1e-12
    assert abs(d["continuous_remaining_250"])<1e-12
    print("FCP_SPATIAL_CLIMATE_COMPONENTS_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description="Species-level decomposition of observed 250-km photo-colour spatial contrast")
    for k in ("photos","worldclim-bio","landscape","prior-pairs","out"):
        p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    selftest()
    if a.self_test:return
    assert a.photos and a.worldclim_bio and a.landscape and a.prior_pairs and a.out
    ids=parent_ids(a.landscape)
    raw,cl=load_original(a.photos)
    cl=sample_climate(cl,a.worldclim_bio)
    groups={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    rows=[]
    for tid,g in raw.groupby("inat_taxon_id",sort=True):
        row=dict(inat_taxon_id=int(tid),species=str(g.species.iloc[0]),
                 genus=str(g.species.iloc[0]).split()[0],
                 cohort=str(g.fcp_source_cohort.iloc[0]),matched_landscape_parent=int(tid) in ids)
        row.update(one(groups.get(int(tid),cl.iloc[:0])))
        rows.append(row)
    d=pd.DataFrame(rows)
    assert len(d)==TOTAL_TAXA and d.source_classifiable.sum()==CLASSIFIABLE_ROWS
    assert int(d.matched_landscape_parent.sum())==1258
    error=check_prior(d,a.prior_pairs)
    d["decomposition_status"]=d.decomposition_status.fillna("pair_model_not_estimable")
    result={"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,"source_taxa":TOTAL_TAXA,
            "photo_sha256":SOURCE_SHA,"bio_sha256":BIO_ARCHIVE_SHA,"landscape_sha256":LAND_SHA,
            "prior_pair_artifact":PAIR_ARTIFACT,"prior_pair_sha256":PAIR_SHA,
            "max_prior_coefficient_abs_error":error,"radius_km":RADIUS,"min_near_far_pairs":MIN_RADIUS_PAIRS,
            "bootstrap":3999,"primary_family":8,
            "scope":"Post hoc descriptive additive decomposition on the exact prior supported pair graph. Observed range-wide minus within-250km colour dissimilarity = signed thermal-associated component + moisture-associated component + remaining observed contrast. Climate components are within-species conditional fitted pair-distance coefficients times observed global-minus-near climate-distance contrasts. Remaining includes geography, season, model residuals and all other processes, not an identified historical component. No mediation, causal attribution, variance explained or independent validation; all eligible photos, no observer split. Matched landscape parent sensitivity overlaps the primary species.",
            "decomposition_status_counts":d.decomposition_status.value_counts().to_dict(),
            "all_eligible":summary(d,SEED),"matched_landscape_parent":summary(d.loc[d.matched_landscape_parent],SEED+1)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_spatial_climate_components.csv.gz",index=False,compression={"method":"gzip","mtime":0},float_format="%.12g")
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_SPATIAL_CLIMATE_COMPONENTS_COMPLETE",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
