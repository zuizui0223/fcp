#!/usr/bin/env python3
"""Distinguish spatial climatic association and interannual thermal anomalies.
Uses all original classified photographs, no observer partition. Aggregate
photos to species x 0.5-degree NOAA cell x observation year/month.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from netCDF4 import Dataset,num2date
from fcp_full4475_hypothesis_census_20261021 import (
    SOURCE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,load_original,all_coords_ok,
)
URL="https://psl.noaa.gov/thredds/fileServer/Datasets/ghcncams/air.mon.mean.nc"
BASE_YEARS=(1981,2010)
PHOTO_YEARS=(2000,2025)
SEED=20261130
BOOT=3999
MIN_UNITS=20
MIN_GROUPS=3
MIN_RESID_DF=12
MIN_RESID_SD=.2
MIN_UNIQUE=.05

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

def sample_noaa(path,d):
    # Nearest grid-cell centres; verify axis orientation instead of guessing.
    d=d.copy()
    with Dataset(path) as nc:
        lat=np.array(nc["lat"][:],float);lon=np.array(nc["lon"][:],float)
        assert np.allclose(lat,89.75-np.arange(360)*.5)
        assert np.allclose(lon,.25+np.arange(720)*.5)
        t=nc["time"];dt=num2date(t[:],t.units,calendar=getattr(t,"calendar","standard"))
        keys=[(int(x.year),int(x.month)) for x in dt]
        ix={k:i for i,k in enumerate(keys)}
        assert len(ix)==len(keys)
        assert all((y,m) in ix for y in range(1981,2026) for m in range(1,13))
        air=nc["air"]
        assert air.dimensions==("time","lat","lon")
        assert str(air.units).strip().lower() in ("degk","k","kelvin","degrees_k","degree_k")
        def read(y,m):
            a=np.ma.asarray(air[ix[y,m],:,:],dtype=float).filled(np.nan)
            a[(a<150)|(a>400)]=np.nan
            return a-273.15
        sums=np.zeros((12,360,720),float)
        counts=np.zeros((12,360,720),np.int16)
        for y in range(BASE_YEARS[0],BASE_YEARS[1]+1):
            for m in range(1,13):
                a=read(y,m);ok=np.isfinite(a)
                sums[m-1]+=np.where(ok,a,0)
                counts[m-1]+=ok
        normals=np.divide(sums,counts,out=np.full_like(sums,np.nan),where=counts>=24)
        d["latcell"]=np.minimum(359,np.floor((90-d.latitude.to_numpy(float))*2).astype(int))
        d["loncell"]=np.floor((d.longitude.to_numpy(float)%360)*2).astype(int)
        d["obs_year"]=d.date.dt.year.astype(int)
        d["obs_month"]=d.date.dt.month.astype(int)
        # PREVIOUS COMPLETE calendar month, so no weather after photograph.
        d["prev_year"]=d.obs_year-(d.obs_month==1).astype(int)
        d["prev_month"]=(d.obs_month-2)%12+1
        rr=d.latcell.to_numpy();cc=d.loncell.to_numpy();mm=d.prev_month.to_numpy()
        d["normal_C"]=normals[mm-1,rr,cc]
        actual=np.full(len(d),np.nan)
        for (y,m),idx in d.groupby(["prev_year","prev_month"],sort=True).indices.items():
            a=read(int(y),int(m))
            actual[idx]=a[rr[idx],cc[idx]]
        d["prior_month_C"]=actual
        d["anomaly_C"]=actual-d.normal_C.to_numpy()
        info={"title":str(getattr(nc,"title","")),"dataset_title":str(getattr(nc,"dataset_title","")),
              "units":str(air.units),"time_first":list(keys[0]),"time_last":list(keys[-1]),
              "grid":[360,720],"baseline_min_month_observations":24,
              "source_url":URL,"source_sha256":digest(path),
              "source_bytes":path.stat().st_size}
    return d,info

def fit(x,y,design):
    if len(x)<MIN_UNITS:return {"status":"insufficient_units"}
    q=np.linalg.lstsq(design,np.column_stack([x,y]),rcond=1e-9)
    rank=int(q[2])
    a=np.column_stack([x,y])-design@q[0]
    r=a[:,0]
    v=float(r@r/len(r))
    raw=float(np.var(x))
    if len(x)-rank-1<MIN_RESID_DF or raw<=0 or v<MIN_RESID_SD**2 or v/raw<MIN_UNIQUE:
        return {"status":"insufficient_unique_temperature_support","residual_df":len(x)-rank-1,
                "resid_sd_C":float(np.sqrt(v)),"unique_fraction":float(v/raw) if raw>0 else None}
    slopes=(r@a[:,1:])/(r@r)
    return {"status":"estimable","residual_df":len(x)-rank-1,"resid_sd_C":float(np.sqrt(v)),
            "unique_fraction":float(v/raw),"label_white":float(slopes[0]),"palette_white":float(slopes[1])}

def one(g):
    r={"climate_photos":len(g),"units_all":0,"repeated_units":0,"repeated_cell_month_groups":0,
       "temporal_status":"insufficient_repeated_units","spatial_status":"insufficient_repeated_units"}
    if not len(g):return r
    cols=["latcell","loncell","obs_month","obs_year"]
    x=g.groupby(cols,sort=True).agg(label_white=("label_white","mean"),
         palette_white=("palette_white","mean"),normal_C=("normal_C","first"),
         anomaly_C=("anomaly_C","first"),photos=("label_white","size")).reset_index()
    r["units_all"]=len(x)
    groupcols=cols[:3]
    x=x.loc[x.groupby(groupcols).obs_year.transform("nunique")>=2].reset_index(drop=True)
    groups=x.groupby(groupcols).ngroup().to_numpy()
    r.update(repeated_units=len(x),repeated_cell_month_groups=int(x.groupby(groupcols).ngroups),
             repeated_photos=int(x.photos.sum()),years=int(x.obs_year.nunique()))
    if len(x)<MIN_UNITS or r["repeated_cell_month_groups"]<MIN_GROUPS or r["years"]<3:return r
    year=pd.get_dummies(x.obs_year,dtype=float).to_numpy()
    cellmonth=pd.get_dummies(groups,dtype=float).to_numpy()
    month=pd.get_dummies(x.obs_month,dtype=float).to_numpy()
    y=x[["label_white","palette_white"]].to_numpy(float)
    an=x.anomaly_C.to_numpy(float);normal=x.normal_C.to_numpy(float)
    # Interannual anomaly contrast WITHIN same cell and calendar month;
    # year indicators remove common species-wide shifts across years.
    a=fit(an,y,np.column_stack([cellmonth,year]))
    # Spatial climate-normal contrast on exactly the same units.
    # Remove observation month, year, anomaly and broad XYZ geography.
    lat=np.deg2rad(89.75-x.latcell.to_numpy(float)*.5)
    lon=np.deg2rad(.25+x.loncell.to_numpy(float)*.5)
    xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    b=fit(normal,y,np.column_stack([month,year,an,xyz]))
    for mode,z in (("temporal",a),("spatial",b)):
        r.update({mode+"_"+k:v for k,v in z.items()})
    return r

def summary(d,mode,seed):
    q=d.loc[d[mode+"_status"].eq("estimable")]
    n=len(q);G=q.genus.nunique()
    if n<50 or G<30:return {"status":"insufficient_species","n":n,"genera":int(G)}
    cols=[mode+"_label_white",mode+"_palette_white"]
    a=q[cols].to_numpy(float)
    codes,_=pd.factorize(q.genus,sort=True)
    sums=np.zeros((G,2));np.add.at(sums,codes,a)
    count=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(seed);draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@count))
    bs=np.array(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    fam=np.quantile(bs,[.025/2,1-.025/2],axis=0)
    return {"status":"estimable","n":n,"genera":int(G),"units":int(q.repeated_units.sum()),
            "photos":int(q.repeated_photos.sum()),"effects":{
                k:{"mean_per_C":float(a[:,i].mean()),"median_per_C":float(np.median(a[:,i])),
                   "fraction_positive":float((a[:,i]>0).mean()),"marginal95":ci[:,i].tolist(),
                   "bonferroni2_approx95":fam[:,i].tolist()} for i,k in enumerate(("label_white","palette_white"))}}

def selftest():
    rng=np.random.default_rng(123)
    cell=np.repeat(np.arange(10),6)
    year=np.tile(np.arange(6),10)
    z=np.column_stack([np.eye(10)[cell],np.eye(6)[year]])
    x=rng.normal(size=60)
    y=np.column_stack([2*x+cell+year,-3*x-cell+year])
    q=fit(x,y,z)
    assert q["status"]=="estimable" and np.allclose([q["label_white"],q["palette_white"]],[2,-3])
    print("FCP_INTERANNUAL_TEMPERATURE_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--photos",type=Path);p.add_argument("--noaa",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.photos and a.noaa and a.out
    raw,cl=load_original(a.photos)
    assert len(raw)==TOTAL_ROWS and len(cl)==CLASSIFIABLE_ROWS
    cl=cl.loc[all_coords_ok(cl)&cl.date.notna().to_numpy()&cl.date.dt.year.between(*PHOTO_YEARS).to_numpy()].copy()
    n_geo_date=len(cl)
    cl,info=sample_noaa(a.noaa,cl)
    cl=cl.dropna(subset=["normal_C","prior_month_C","anomaly_C"]).copy()
    cl["label_white"]=cl.morph.eq("white").astype(float)
    cl["palette_white"]=cl.palette_norm9.map(lambda a:float(a[0]))
    groups={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    rows=[]
    for tid,g in raw.groupby("inat_taxon_id",sort=True):
        r={"inat_taxon_id":int(tid),"species":str(g.species.iloc[0]),"genus":str(g.species.iloc[0]).split()[0]}
        r.update(one(groups.get(int(tid),cl.iloc[:0])))
        rows.append(r)
    d=pd.DataFrame(rows);assert len(d)==TOTAL_TAXA
    common=d.loc[d.temporal_status.eq("estimable")&d.spatial_status.eq("estimable")]
    j={"source_taxa":TOTAL_TAXA,"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,
       "source_photo_sha256":SOURCE_SHA,"noaa":info,"photo_years":PHOTO_YEARS,"baseline_years":BASE_YEARS,
       "geo_date_photo_n":n_geo_date,"climate_complete_photo_n":len(cl),"bootstrap":BOOT,
       "scope":"Exploratory species-equal comparison of colour associations with preceding full month's interannual temperature anomaly (primary, within species x cell x calendar month, year FE) and climatological temperature (secondary, same repeated cell-month-year units, month/year, anomaly and XYZ adjustment). Two primary temporal outcomes with approximate Bonferroni intervals. Both spatial and common-species panels descriptive. Cells 0.5 degree; gridded air temperature is not local flower temperature. Unit means of all photos, no observer split, no causal selection or plasticity inference. NOAA source is mutable; original downloaded bytes retained as run artifact and SHA recorded.",
       "temporal_status_counts":d.temporal_status.value_counts().to_dict(),
       "spatial_status_counts":d.spatial_status.value_counts().to_dict(),
       "primary_temporal":summary(d,"temporal",SEED),"secondary_spatial":summary(d,"spatial",SEED+1),
       "matched_temporal":summary(common,"temporal",SEED+2),"matched_spatial":summary(common,"spatial",SEED+3)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_temporal_temperature.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_INTERANNUAL_TEMPERATURE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
