#!/usr/bin/env python3
"""Does a species' earlier colour direction organize later recurring geography?"""
import argparse,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_axis_realization_recurrence_20261210 import calibration,three_split
from fcp_geographic_colour_persistence_20261206 import (
    load_original,all_coords_ok,xy,PHOTO_LABELS,FRACTIONS,CAT,PAL,COLS,sha,PHOTO_SHA
)
from disttrait.geometry import two_mode_axis,one_vs_rest_contrast

PARENT="beb837bd24a81bf90968f6bab2ad989677b4a172ef9c5c5e3e3ef89cd5e2c3ae"
RAW=["raw_"+x for x in FRACTIONS]
FLOOR=.01
MIN_TAXA=100
MIN_GENERA=40
BOOT=4999
SEED=20261211
Q=one_vs_rest_contrast(9)
I=np.eye(9)
N=np.ones(9)/3
P=I-np.outer(N,N)-np.outer(Q,Q)

def matrices(b,c):
    def agg(g):
        z=g.groupby(["ix","iy","month","year"],sort=True)[RAW].mean().reset_index()
        return z.groupby(["ix","iy","month"],sort=True)[RAW].mean().reset_index()
    j=agg(b).merge(agg(c),on=["ix","iy","month"],suffixes=("_early","_late"),validate="one_to_one")
    xs=[];ys=[];cells=set();npairs=0
    for _,h in j.groupby("month",sort=True):
        if len(h)<2:continue
        cells.update(zip(h.ix,h.iy));u,v=np.triu_indices(len(h),1);npairs+=len(u)
        a=h[[k+"_early" for k in RAW]].to_numpy(float)
        z=h[[k+"_late" for k in RAW]].to_numpy(float)
        x=a[u]-a[v];y=z[u]-z[v]
        xs.append((x.T@y+y.T@x)/(4*len(x)))
        ys.append((x.T@x+y.T@y)/(4*len(x)))
    assert len(cells)>=3 and npairs>=3
    C=np.stack(xs).mean(0);A=np.stack(ys).mean(0)
    assert np.linalg.norm(C@N)<1e-10 and np.linalg.norm(A@N)<1e-10
    return C,A,len(cells),npairs

def score(C,A,u):
    t=float(np.trace(A));ct=float(np.trace(C))
    assert t>0 and abs(ct)<=t+1e-10
    W=float((u@Q)**2)
    # Excess aligned recurrence beyond its share of observed variation.
    H=(C-(ct/t)*A)/t
    assert abs(np.trace(H))<1e-10
    own=float(u@H@u);white=float(Q@H@Q)
    # Analytical mean over unit zero-sum axes with exactly the same W,
    # uniformly rotating the seven-dimensional chromatic complement.
    expected=W*white+(1-W)*float(np.trace(P@H))/7
    assert np.isclose(expected,(W-(1-W)/7)*white,atol=1e-10)
    ap=float(u@A@u/t);aq=float(Q@A@Q/t)
    assert -1e-10<=ap<=1+1e-10 and -1e-10<=aq<=1+1e-10
    return {"raw_total_opportunity":t,"raw_total_recurrence":ct/t,"W":W,
        "own_opportunity_share":ap,"white_opportunity_share":aq,
        "own_cross_over_total_opportunity":float(u@C@u/t),
        "white_cross_over_total_opportunity":float(Q@C@Q/t),
        "own_excess":own,"white_excess":white,"same_W_rotation_expected_excess":expected,
        "own_minus_rotation":own-expected,"own_minus_white_descriptive":own-white}

def selftest():
    assert np.allclose(P@P,P) and np.isclose(np.trace(P),7)
    u=np.array([0.,1.,-1.,0.,0.,0.,0.,0.,0.])/np.sqrt(2)
    A=np.outer(u,u)+np.outer(Q,Q)
    C=np.outer(u,u)
    z=score(C,A,u)
    assert np.isclose(z["own_excess"],.25) and np.isclose(z["white_excess"],-.25)
    assert np.isclose(z["own_minus_rotation"],.25-.25/7)
    assert np.isclose(score(A,A,u)["own_excess"],0)
    assert np.isclose(score(C,A,Q)["own_minus_rotation"],0)
    assert np.isclose(score(C,A,-u)["own_excess"],z["own_excess"])
    print("FCP_HISTORICAL_AXIS_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest()
    assert sha(a.photos)==PHOTO_SHA and sha(a.parent)==PARENT
    with zipfile.ZipFile(a.parent) as z:
        assert z.testzip() is None
        ledger=pd.read_csv(z.open("three_era_calibration_4475.csv"))
    assert len(ledger)==4475 and ledger.inat_taxon_id.is_unique
    old=ledger[ledger.status.eq("estimable")].set_index("species")
    assert len(old)==178 and old.genus.nunique()==136
    raw,d=load_original(a.photos)
    assert len(raw)==447500 and len(d)==227107
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    q["year"]=q.date.dt.year.astype(int);q["month"]=q.date.dt.month.astype(int)
    xx,yy=xy(q.latitude,q.longitude);q["ix"]=np.floor(xx/100000).astype(int);q["iy"]=np.floor(yy/100000).astype(int)
    p9=np.stack(q.palette_norm9.to_numpy())
    assert np.allclose(p9.sum(1),1,atol=1e-12)
    for k,label in zip(CAT,PHOTO_LABELS):q[k]=q.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):q[k]=np.sqrt(p9[:,i])
    for i,k in enumerate(RAW):q[k]=p9[:,i]
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=q[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    q=q[~q.observation_id.isin(conflict[conflict.gt(1)].index)]
    obs=q.groupby(["observation_id"]+key,sort=True)[COLS+RAW].mean().reset_index()
    assert obs.observation_id.is_unique and len(obs)==227107
    rows=[];err=0.
    for sp,g in obs[obs.species.isin(old.index)].groupby("species",sort=True):
        h=old.loc[sp];prev=calibration(g)
        assert prev["status"]=="estimable",(sp,prev)
        for k in ("cut1","cut2","calibration_n","middle_n","late_n","later_pairs","later_cells"):
            assert prev[k]==h[k],(sp,k)
        for k in ("W","calibration_dispersion","calibration_minor_fraction","later_alignment","later_cross","later_opportunity","later_mean_distance_km_projected","later_year_gap"):
            e=abs(prev[k]-float(h[k]));err=max(err,e);assert e<1e-10,(sp,k,e)
        u,v=three_split(g)
        early=g[g.year<=u];mid=g[(g.year>u)&(g.year<=v)];late=g[g.year>v]
        assert early.year.max()<mid.year.min()<=mid.year.max()<late.year.min()
        p=early[PAL].to_numpy(float)**2
        assert np.allclose(p,early[RAW].to_numpy(float),atol=1e-12)
        unit=two_mode_axis(p).unit_axis
        C,A,cells,pairs=matrices(mid,late)
        assert cells==h.later_cells and pairs==h.later_pairs
        t=float(np.trace(A))
        r={"species":sp,"genus":sp.split()[0],"cut1":u,"cut2":v,"W":float(h.W),
           "raw_total_opportunity":t,"raw_eligible":t>=FLOOR,"later_pairs":pairs}
        if r["raw_eligible"]:
            r.update(score(C,A,unit));assert abs(r["W"]-h.W)<1e-10
        rows.append(r)
    t=pd.DataFrame(rows)
    assert len(t)==178 and t.genus.nunique()==136
    e=t[t.raw_eligible].copy();ng=int(e.genus.nunique())
    result={"stage":"Historical species-specific colour axis and later geographic recurrence",
        "source_photo_sha256":PHOTO_SHA,"parent_zip_sha256":PARENT,
        "parent_replayed_taxa":len(t),"parent_max_error":err,"raw_opportunity_floor":FLOOR,
        "taxa":len(e),"genera":ng,"attrition_raw_opportunity":len(t)-len(e),
        "status":"estimable_exploratory" if len(e)>=MIN_TAXA and ng>=MIN_GENERA else "insufficient_support",
        "means":{},"primary":{},
        "scope":"Same 178-species frozen three-era panel, raw nine-palette linear simplex for both calibration unit displacement and later geographic contrasts. No identical observations reused between axis estimation and outcome. E(u)=[u^T C u - (u^T A u/trace A) trace C]/trace A. Positive E represents excess signed recurrence relative to component opportunity; not a causal fraction or ordinary correlation. Second contrast compares E(u) with the analytical mean of E over axes with same W and uniformly rotated seven-dimensional orthogonal chromatic part. This rotation benchmark is geometric, not a model of ecological, genetic or pigment constraints. Both primary contrasts use common raw-opportunity gate and family-two genus bootstrap; fixed white and own-minus-white are descriptive. No refit of original biological estimates, no independent provider or causal mechanism."}
    if len(e):
        fields=["W","raw_total_recurrence","own_opportunity_share","white_opportunity_share","own_cross_over_total_opportunity","white_cross_over_total_opportunity","own_excess","white_excess","same_W_rotation_expected_excess","own_minus_rotation","own_minus_white_descriptive"]
        result["means"]={k:float(e[k].mean()) for k in fields}
    if result["status"]=="estimable_exploratory":
        groups=list(e.groupby("genus",sort=True))
        rng=np.random.default_rng(SEED);ix=rng.integers(0,len(groups),size=(BOOT,len(groups)))
        den=np.array([len(h) for _,h in groups])[ix].sum(1)
        for k in ("own_excess","own_minus_rotation"):
            sums=np.array([h[k].sum() for _,h in groups]);draw=sums[ix].sum(1)/den
            result["primary"][k]={"estimate":float(e[k].mean()),"family2_interval":np.quantile(draw,[.0125,.9875]).tolist(),"positive":int((e[k]>1e-12).sum()),"negative":int((e[k]< -1e-12).sum()),"near_zero":int((e[k].abs()<=1e-12).sum())}
    a.out.mkdir(parents=True,exist_ok=True)
    t.to_csv(a.out/"historical_axis_species.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_HISTORICAL_AXIS_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
