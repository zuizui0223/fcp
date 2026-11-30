#!/usr/bin/env python3
"""Temperature-associated spatial sorting of white vs chromatic photographic variation.
Same supported photo pairs as frozen 250-km decomposition, no observer split.
"""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from fcp4475_spatial_climate_components_20261130 import (
    SOURCE_SHA,BIO_ARCHIVE_SHA,LAND_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,
    PHOTO_LABELS,load_original,sample_climate,all_coords_ok,distance_km,
    parent_ids,regress,decompose_250,BIO,CLIMATE_SD,MIN_PHOTOS,MIN_PAIRS,BIN_WIDTH,
    RADIUS,
)
from fcp4475_white_chromatic_landscape_20261127 import decompose
PRIOR_ARTIFACT=15389138807
PRIOR_SHA="ae67ef4777bf1cbe186ff758f5f92607d771301c3b8ab139f3103923f9cb0599"
BASE_FLOOR=.01
SEED=20261130
BOOT=3999
TYPES=("categorical","continuous")
COMP=("white","chromatic")

def axis_components(labels,p,u,v,E,Y,logdist,groups,total):
    out={}
    near=logdist<=np.log1p(RADIUS)
    for j,(typ,(w,c)) in enumerate(decompose(labels,p,u,v).items()):
        assert np.allclose(w+c,Y[:,j],atol=1e-10,rtol=0)
        f=regress(E,np.column_stack([w,c]),logdist,groups)
        assert f["status"]=="estimable"
        slopes=[f["categorical_thermal"],f["continuous_thermal"]]
        moisture=[f["categorical_moisture"],f["continuous_moisture"]]
        assert abs(sum(slopes)-total[typ+"_thermal"])<1e-10
        assert abs(sum(moisture)-total[typ+"_moisture"])<1e-10
        for k,a,bt,bm in zip(COMP,(w,c),slopes,moisture):
            base=float(a.mean())
            observed=base-float(a[near].mean())
            th=bt*total["thermal_distance_contrast_sd"]
            mo=bm*total["moisture_distance_contrast_sd"]
            key=typ+"_"+k
            out.update({key+"_baseline":base,key+"_observed":observed,
                        key+"_thermal_slope":bt,key+"_thermal":th,
                        key+"_moisture":mo,key+"_remaining":observed-th-mo})
            if base>=BASE_FLOOR:
                out[key+"_thermal_relative"]=th/base
        for k in ("observed","thermal","moisture","remaining"):
            assert abs(sum(out[typ+"_"+c+"_"+k] for c in COMP)-total[typ+"_"+k+"_250"])<1e-10
    return out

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
        if out["decomposition_status"]=="estimable":
            out.update(axis_components(labels,p,u,v,E,Y,logdist,groups,out))
    return out



def authenticate(d,path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==PRIOR_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="species_spatial_climate_components.csv.gz"]
        assert len(names)==1
        old=pd.read_csv(io.BytesIO(z.read(names[0])),compression="gzip")
    assert len(old)==TOTAL_TAXA and old.inat_taxon_id.is_unique
    old=old.set_index("inat_taxon_id").reindex(d.inat_taxon_id)
    assert np.array_equal(old.status.to_numpy(),d.status.to_numpy())
    assert np.array_equal(old.pair_n.to_numpy(),d.pair_n.to_numpy())
    assert np.array_equal(old.decomposition_status.to_numpy(),d.decomposition_status.to_numpy())
    ok=d.decomposition_status.eq("estimable").to_numpy()
    assert ok.sum()==1640
    keys=[t+"_"+k+"_250" for t in TYPES for k in ("observed","thermal","moisture","remaining")]
    err=float(np.max(np.abs(old.loc[ok,keys].to_numpy(float)-d.loc[ok,keys].to_numpy(float))))
    assert err<1e-9
    return err

def estimate(q,typ,relative,seed):
    suffix="_thermal_relative" if relative else "_thermal"
    a=q[[typ+"_"+c+suffix for c in COMP]].to_numpy(float)
    a=np.column_stack([a,a[:,0]-a[:,1]])
    if len(q)<50 or q.genus.nunique()<30:
        return {"status":"insufficient_support","n":len(q),"genera":int(q.genus.nunique())}
    assert np.isfinite(a).all()
    codes,_=pd.factorize(q.genus,sort=True)
    G=q.genus.nunique()
    sums=np.zeros((G,3))
    np.add.at(sums,codes,a)
    counts=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(seed)
    draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@counts))
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    fam=np.quantile(bs,[.025/6,1-.025/6],axis=0)
    return {"status":"estimable","n":len(q),"genera":int(G),
            "mean_baseline":{c:float(q[typ+"_"+c+"_baseline"].mean()) for c in COMP},
            "effects":{k:{"estimate":float(a[:,i].mean()),"marginal95":ci[:,i].tolist(),
                          "bonferroni6_approx95":fam[:,i].tolist()}
                       for i,k in enumerate(("white","chromatic","white_minus_chromatic"))}}

def summary(d):
    x=d[d.decomposition_status.eq("estimable")]
    ans={}
    for j,t in enumerate(TYPES):
        q=x.dropna(subset=[t+"_"+c+"_thermal_relative" for c in COMP])
        ans[t]={"full_absolute_descriptive":estimate(x,t,False,SEED+j*10),
                "matched_absolute_descriptive":estimate(q,t,False,SEED+j*10+1),
                "primary_relative":estimate(q,t,True,SEED+j*10+2)}
    return ans

def selftest():
    labels=np.array([0,1,2,0])
    p=np.eye(9)[[0,1,2,0]]
    u,v=np.triu_indices(4,1)
    a=decompose(labels,p,u,v)
    for k,(w,c) in a.items():
        assert np.allclose(w+c,(labels[u]!=labels[v]).astype(float))
    print("FCP_THERMAL_COLOUR_AXIS_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("photos","worldclim-bio","landscape","prior-spatial","out"):
        p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    selftest()
    if a.self_test:return
    assert a.photos and a.worldclim_bio and a.landscape and a.prior_spatial and a.out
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
    d["decomposition_status"]=d.decomposition_status.fillna("pair_model_not_estimable")
    err=authenticate(d,a.prior_spatial)
    j={"source_taxa":TOTAL_TAXA,"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,
       "source_photo_sha256":SOURCE_SHA,"bio_sha256":BIO_ARCHIVE_SHA,"landscape_sha256":LAND_SHA,
       "prior_spatial_artifact":PRIOR_ARTIFACT,"prior_spatial_sha256":PRIOR_SHA,
       "max_prior_component_abs_error":err,"spatial_taxa":1640,"radius_km":RADIUS,
       "component_baseline_floor":BASE_FLOOR,"primary_family":6,"bootstrap":BOOT,
       "scope":"Exploratory species-equal conditional thermal-distance contributions on exactly reproduced 250-km pair graph. Decompose colour mismatch into white/rest and chromatic components with same model design; compare relative contribution to each component's own range-wide pair baseline on identical eligible taxa within each colour metric. Absolute components are descriptive and exactly additive. Family6 applies only to primary relative contrasts (two colour measures x three contrasts); matched absolute estimates not additional confirmations. White photo contrast is not molecular pigment loss. No causal selection, genetic morph or independent validation inference; no observer split.",
       "results":summary(d)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_thermal_colour_axes.csv.gz",index=False,compression={"method":"gzip","mtime":0},float_format="%.12g")
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_THERMAL_COLOUR_AXIS_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
