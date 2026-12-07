#!/usr/bin/env python3
"""Chronologically disjoint, calendar-month matched geographic colour repeatability."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_full4475_hypothesis_census_20261021 import load_original,all_coords_ok,PHOTO_LABELS,FRACTIONS,sha
from fcp_geographic_bee_partner_turnover_20261204 import xy
MIN_YEARS=2
MIN_CELLS=3
MIN_PAIRS=3
MIN_TAXA=20
MIN_GENERA=10
BOOT=4999
SEED=20261206
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
CAT=["cat_"+k for k in PHOTO_LABELS]
PAL=["pal_"+k for k in FRACTIONS]
COLS=CAT+PAL

def year_split(g):
    counts=g.groupby("year").size().sort_index()
    if len(counts)<2*MIN_YEARS:return None
    v=counts.to_numpy();cs=np.cumsum(v)
    options=np.arange(MIN_YEARS-1,len(v)-MIN_YEARS)
    idx=int(options[np.argmin(np.abs(2*cs[options]-v.sum()))])
    return int(counts.index[idx])

def contrasts(a,b):
    # Two independently sampled estimates of the same spatial displacement.
    # All cell pairs are dependent; only species are comparative units.
    u,v=np.triu_indices(len(a),1)
    x=a[u]-a[v];y=b[u]-b[v]
    cross=.5*np.sum(x*y,axis=1)
    earlier=.5*np.sum(x*x,axis=1)
    later=.5*np.sum(y*y,axis=1)
    # Orthogonal white/rest contrast, descriptive additive components.
    w=np.full(a.shape[1],-1/(a.shape[1]-1));w[0]=1;w/=np.linalg.norm(w)
    white=.5*(x@w)*(y@w)
    return np.column_stack([cross,earlier,later,white,cross-white])

def species_fit(g):
    cut=year_split(g)
    if cut is None:return None
    g=g.copy();g["era"]=(g.year>cut).astype(int)
    # Equal weight to distinct observation IDs within each cell/month/year,
    # then years equally within each cell/month/era.
    agg=g.groupby(["ix","iy","month","era","year"],sort=True)[COLS].mean().reset_index()
    cnt=agg.groupby(["ix","iy","month","era"]).size().rename("years")
    a=agg.groupby(["ix","iy","month","era"],sort=True)[COLS].mean().join(cnt).reset_index()
    early=a.loc[a.era.eq(0)].drop(columns="era")
    late=a.loc[a.era.eq(1)].drop(columns="era")
    j=early.merge(late,on=["ix","iy","month"],suffixes=("_early","_late"),validate="one_to_one")
    pieces=[];rows=[];cells=set()
    for mo,h in j.groupby("month",sort=True):
        if len(h)<2:continue
        cells.update(zip(h.ix,h.iy))
        z=[]
        for ks in [CAT,PAL]:
            z.append(contrasts(h[[k+"_early" for k in ks]].to_numpy(float),
                               h[[k+"_late" for k in ks]].to_numpy(float)))
        v=np.column_stack(z)
        pieces.append(v)
        rows.append({"month":int(mo),"cells":len(h),"pairs":len(v)})
    n_pairs=sum(r["pairs"] for r in rows)
    base={"cut_year":cut,"early_years":int(g.loc[g.era.eq(0),"year"].nunique()),
          "late_years":int(g.loc[g.era.eq(1),"year"].nunique()),
          "early_observations":int(g.era.eq(0).sum()),"late_observations":int(g.era.eq(1).sum()),
          "matched_cell_months":len(j),"months_with_pairs":len(rows),"distinct_matched_cells":len(cells),
          "pairs_descriptive":n_pairs}
    if len(cells)<MIN_CELLS or n_pairs<MIN_PAIRS:
        return base|{"eligible":False}
    # Each available calendar month equally weighted; pair means within month.
    m=np.stack([v.mean(axis=0) for v in pieces]).mean(axis=0)
    assert np.isfinite(m).all()
    assert np.isclose(m[0],m[3]+m[4]) and np.isclose(m[5],m[8]+m[9])
    return base|{"eligible":True}|dict(zip([f"{k}_{s}" for k in ("categorical","continuous")
        for s in ("cross","early_sq","late_sq","white_cross","other_cross")],map(float,m)))

def selftest():
    x=np.array([[1.,0.],[0.,1.],[.5,.5]])
    a=contrasts(x,x)
    assert np.allclose(a[:,0],a[:,1]) and np.allclose(a[:,0],a[:,2])
    y=np.array([[0.,1.],[1.,0.]])
    assert np.allclose(contrasts(y,y[::-1])[:,0],[-1.])
    assert np.allclose(a[:,0],a[:,3]+a[:,4])
    t=pd.DataFrame({"year":[2000,2001,2002,2003,2004,2004]})
    assert year_split(t)==2002
    assert year_split(t[t.year<2003]) is None
    print("FCP_GEOGRAPHIC_COLOUR_PERSISTENCE_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--photos",type=Path);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.photos is not None and a.out is not None and sha(a.photos)==PHOTO_SHA
    a.out.mkdir(parents=True,exist_ok=True)
    raw,d=load_original(a.photos)
    names=raw[["inat_taxon_id","species"]].drop_duplicates()
    assert len(names)==4475 and names.species.is_unique
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    q["year"]=q.date.dt.year.astype(int);q["month"]=q.date.dt.month.astype(int)
    xx,yy=xy(q.latitude,q.longitude)
    q["ix"]=np.floor(xx/100000).astype(int);q["iy"]=np.floor(yy/100000).astype(int)
    for k,label in zip(CAT,PHOTO_LABELS):q[k]=q.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):q[k]=np.sqrt(np.array([x[i] for x in q.palette_norm9]))
    # Do not assign a multiply recorded observation to conflicting cells/dates/taxa.
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=q[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    bad=conflict[conflict.gt(1)].index
    q=q.loc[~q.observation_id.isin(bad)].copy()
    obs=q.groupby(["observation_id"]+key,sort=True)[COLS].mean().reset_index()
    assert obs.observation_id.is_unique
    rows=[]
    for sp,g in obs.groupby("species",sort=True):
        rec=species_fit(g)
        if rec is not None:rows.append({"species":sp,"genus":sp.split()[0]}|rec)
    cols=["species","genus","cut_year","early_years","late_years","early_observations","late_observations",
          "matched_cell_months","months_with_pairs","distinct_matched_cells","pairs_descriptive","eligible"]+[
          f"{k}_{s}" for k in ("categorical","continuous") for s in ("cross","early_sq","late_sq","white_cross","other_cross")]
    r=pd.DataFrame(rows,columns=cols);e=r.loc[r.eligible.eq(True)].copy()
    n=len(e);ng=int(e.genus.nunique());ok=n>=MIN_TAXA and ng>=MIN_GENERA
    cover=names.merge(r[["species","cut_year","matched_cell_months","distinct_matched_cells","pairs_descriptive","eligible"]],on="species",how="left",validate="one_to_one")
    cover["eligible"]=cover.eligible.eq(True)
    cover["dated_observations"]=cover.species.map(obs.groupby("species").size()).fillna(0).astype(int)
    assert len(cover)==4475 and int(cover.eligible.sum())==n
    out={"status":"estimable_exploratory" if ok else "insufficient_taxonomic_support",
         "taxa":n,"genera":ng,"pairs_descriptive":int(e.pairs_descriptive.sum()),
         "effects":{}}
    for k in ("categorical","continuous"):
        v=e[k+"_cross"].to_numpy(float)
        sums={s:float(e[k+"_"+s].mean()) if n else None for s in ("cross","early_sq","late_sq","white_cross","other_cross")}
        den=np.sqrt(sums["early_sq"]*sums["late_sq"]) if n else 0.
        z=sums|{"positive":int((v>0).sum()),"negative":int((v<0).sum()),
               "zero":int((v==0).sum()),"descriptive_alignment":sums["cross"]/den if den>0 else None,
               "family2_interval":None}
        if ok:
            groups=[h[k+"_cross"].to_numpy(float) for _,h in e.groupby("genus",sort=True)]
            rng=np.random.default_rng(SEED)
            draw=[np.concatenate([groups[i] for i in rng.integers(len(groups),size=len(groups))]).mean() for _ in range(BOOT)]
            z["family2_interval"]=np.quantile(draw,[.0125,.9875]).tolist()
        out["effects"][k]=z
    r.to_csv(a.out/"species_persistence.csv",index=False)
    cover.to_csv(a.out/"species_coverage_4475.csv",index=False)
    j={"stage":"Chronologically disjoint geographic colour repeatability",
       "source_sha256":PHOTO_SHA,"coverage":{"source_photos":len(raw),"classifiable_photos":len(d),
       "eligible_dated_photo_rows":len(q),"conflicting_observation_ids_excluded":len(bad),
       "distinct_observations":len(obs),"taxa_with_four_year_split":len(r)},
       "result":out,
       "scope":"Fixed EPSG6933 100 km cells; exact month matching across disjoint whole-year periods; split selected only by observation counts with >=2 observed years per era. Collapse observation IDs, average years within each era and cell/month; compare same spatial cell pair early vs late with half dot product, equal months then species. Require >=3 distinct matched cells and >=3 within-month pairs, >=20 taxa and >=10 genera for two-outcome genus bootstrap intervals. White-axis and residual dot-product components descriptive. This tests repeated geographic photographic differences, not individual repeatability, unchanged allele frequencies, population-level polymorphism or fitness. Shared observers, local photo biases, within-era timing and composition remain; not independent platform evidence."}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_GEOGRAPHIC_COLOUR_PERSISTENCE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
