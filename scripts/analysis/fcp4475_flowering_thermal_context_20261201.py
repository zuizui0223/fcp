#!/usr/bin/env python3
"""Test thermal-context dependence of within-species photographic colour.

Use the frozen NOAA GHCN-CAMS source and identical classifiable photographs.
A 15 C knot is an operational comparison, NOT a fitted physiological threshold.
Estimate cold-side and warm-side slopes on the same species with support on
both sides. Adjust calendar month, year, broad geography and prior-month
anomaly. Species-level coefficients and genus bootstrap; no observer split.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp4475_interannual_temperature_20261130 import (
    SOURCE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,PHOTO_YEARS,BASE_YEARS,
    load_original,all_coords_ok,sample_noaa,digest,
)
from fcp4475_pooled_interannual_temperature_20261201 import NOAA_SHA,NOAA_ARTIFACT,NOAA_ZIP_SHA

KNOT=15.
SEED=20261201
BOOT=3999
FAMILY=6
OUTCOMES=("label_white","palette_white")
NAMES=[f"{y}_{k}" for y in OUTCOMES for k in ("cold","warm","warm_minus_cold")]

def fit(x,Y,Z):
    # Piecewise basis continuous at the fixed knot.
    T=x-KNOT
    A=np.column_stack([np.minimum(T,0),np.maximum(T,0)])
    B=np.column_stack([A,Y])
    coef,_,rank,_=np.linalg.lstsq(Z,B,rcond=1e-9)
    R=B-Z@coef
    R0=R[:,:2]
    n=len(x)
    if n-rank-2<10:
        return {"status":"insufficient_residual_df","residual_df":int(n-rank-2)}
    # Unique exposure SD after the other hinge arm and nuisance terms.
    unique=[]
    for j in range(2):
        a=R0[:,j];b=R0[:,1-j];bb=float(b@b)
        z=a-b*float(a@b)/bb if bb>1e-12 else a
        unique.append(float(np.sqrt(np.mean(z*z))))
    rec={"residual_df":int(n-rank-2),"cold_unique_sd_C":unique[0],"warm_unique_sd_C":unique[1]}
    if min(unique)<.3 or np.linalg.matrix_rank(R0)!=2:
        return dict(rec,status="insufficient_unique_exposure")
    beta=np.linalg.lstsq(R0,R[:,2:],rcond=None)[0]
    assert np.isfinite(beta).all()
    out={}
    for j,y in enumerate(OUTCOMES):
        a,b=beta[:,j]
        out.update({y+"_cold":float(a),y+"_warm":float(b),y+"_warm_minus_cold":float(b-a)})
    return dict(rec,status="estimable",**out)

def one(g):
    d={"climate_photos":len(g),"units":0,"cold_units":0,"warm_units":0,
       "cold_cells":0,"warm_cells":0,"status":"insufficient_units"}
    if not len(g):return d
    cols=["latcell","loncell","obs_month","obs_year"]
    u=g.groupby(cols,sort=True).agg(label_white=("label_white","mean"),
           palette_white=("palette_white","mean"),normal_C=("normal_C","first"),
           anomaly_C=("anomaly_C","first"),photos=("label_white","size")).reset_index()
    x=u.normal_C.to_numpy(float)
    cold=x<KNOT
    warm=x>KNOT
    n=len(u)
    d.update(units=n,cold_units=int(cold.sum()),warm_units=int(warm.sum()),
             cold_cells=len(u.loc[cold,cols[:2]].drop_duplicates()),
             warm_cells=len(u.loc[warm,cols[:2]].drop_duplicates()))
    if n<30:return d
    if min(d["cold_units"],d["warm_units"])<8 or min(d["cold_cells"],d["warm_cells"])<3:
        return dict(d,status="insufficient_support_on_both_sides")
    lat=np.deg2rad(89.75-u.latcell.to_numpy(float)*.5)
    lon=np.deg2rad(.25+u.loncell.to_numpy(float)*.5)
    xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    Z=np.column_stack([pd.get_dummies(u.obs_month,dtype=float).to_numpy(),
                       pd.get_dummies(u.obs_year,dtype=float).to_numpy(),
                       xyz,u.anomaly_C.to_numpy(float)])
    q=fit(x,u[list(OUTCOMES)].to_numpy(float),Z)
    d.update(q)
    if d["status"]=="estimable":
        d["normal_min_C"]=float(x.min());d["normal_max_C"]=float(x.max())
        d["mean_normal_C"]=float(x.mean())
        d["informative_photos"]=int(u.photos.sum())
    return d

def summarize(d):
    q=d[d.status.eq("estimable")]
    n=len(q);G=q.genus.nunique()
    if n<50 or G<30:return {"status":"insufficient_species","n":n,"genera":int(G)}
    a=q[NAMES].to_numpy(float)
    codes,_=pd.factorize(q.genus,sort=True)
    sums=np.zeros((G,FAMILY));np.add.at(sums,codes,a)
    counts=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(SEED)
    draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@counts))
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    fam=np.quantile(bs,[.025/FAMILY,1-.025/FAMILY],axis=0)
    return {"status":"estimable","n":n,"genera":int(G),"units":int(q.units.sum()),
            "photos":int(q.informative_photos.sum()),
            "median_cold_unique_sd_C":float(q.cold_unique_sd_C.median()),
            "median_warm_unique_sd_C":float(q.warm_unique_sd_C.median()),
            "effects":{k:{"mean_per_C":float(a[:,i].mean()),"median_per_C":float(np.median(a[:,i])),
                          "fraction_positive":float((a[:,i]>0).mean()),
                          "genus_ci95":ci[:,i].tolist(),"bonferroni6_approx95":fam[:,i].tolist()}
                       for i,k in enumerate(NAMES)}}

def selftest():
    rng=np.random.default_rng(431)
    x=np.linspace(0,30,100)
    Z=np.column_stack([np.ones(100),rng.normal(size=100),rng.normal(size=100)])
    A=np.column_stack([np.minimum(x-KNOT,0),np.maximum(x-KNOT,0)])
    Y=A@np.array([[.1,.3],[.2,-.2]])+Z@np.array([[1.,2.],[.1,.5],[-.6,.2]])
    v=fit(x,Y,Z)
    assert v["status"]=="estimable"
    assert np.allclose([v[k] for k in NAMES],[.1,.2,.1,.3,-.2,-.5])
    print("FCP_THERMAL_CONTEXT_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("photos","noaa","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.photos and a.noaa and a.out
    assert digest(a.noaa)==NOAA_SHA
    raw,cl=load_original(a.photos)
    assert len(raw)==TOTAL_ROWS and len(cl)==CLASSIFIABLE_ROWS
    cl=cl.loc[all_coords_ok(cl)&cl.date.notna().to_numpy()&cl.date.dt.year.between(*PHOTO_YEARS).to_numpy()].copy()
    assert len(cl)==199919
    cl,info=sample_noaa(a.noaa,cl)
    cl=cl.dropna(subset=["normal_C","prior_month_C","anomaly_C"]).copy()
    assert len(cl)==199575 and info["source_sha256"]==NOAA_SHA
    cl["label_white"]=cl.morph.eq("white").astype(float)
    cl["palette_white"]=cl.palette_norm9.map(lambda z:float(z[0]))
    groups={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    rows=[]
    for tid,g in raw.groupby("inat_taxon_id",sort=True):
        tid=int(tid);s=str(g.species.iloc[0])
        rows.append(dict(inat_taxon_id=tid,species=s,genus=s.split()[0],
                         **one(groups.get(tid,cl.iloc[:0]))))
    d=pd.DataFrame(rows)
    assert len(d)==TOTAL_TAXA and d.climate_photos.sum()==199575
    j={"source_taxa":TOTAL_TAXA,"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,
       "climate_complete_photos":199575,"source_photo_sha256":SOURCE_SHA,"noaa":info,
       "noaa_artifact_id":NOAA_ARTIFACT,"noaa_zip_sha256":NOAA_ZIP_SHA,
       "baseline_years":BASE_YEARS,"photo_years":PHOTO_YEARS,"operational_knot_C":KNOT,
       "primary_family":FAMILY,"bootstrap":BOOT,
       "scope":"Exploratory, fixed 15 C knot operational comparison; not an estimated physiological threshold. Species-specific continuous two-arm regression of photographic white outcomes on preceding full month's 1981–2010 climatological air temperature, conditional on calendar month, year, anomaly and broad XYZ geography. Equal species mean on exact same eligible species for both arms and outcomes. Require both arms and unique exposure support; no observer split. No causal plasticity, pigment regulation or genetic morph inference. Spatial association and prior temporal model have different support and estimands.",
       "status_counts":d.status.value_counts().to_dict(),"primary":summarize(d)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_thermal_context.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_THERMAL_CONTEXT_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
