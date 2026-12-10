#!/usr/bin/env python3
"""Relative colour-axis recurrence and temporally separated W moderation."""
import argparse, itertools, json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_geographic_colour_persistence_20261206 import (
    load_original,all_coords_ok,xy,PHOTO_LABELS,FRACTIONS,CAT,PAL,COLS,
    contrasts,year_split,sha,PHOTO_SHA,MIN_CELLS,MIN_PAIRS
)
from disttrait.geometry import two_mode_axis,one_vs_rest_contrast

KINDS=("categorical","continuous")
AXES=("white","other")
BASE_KEYS=("cross","early_sq","late_sq","white_cross","other_cross")
EXTRA_KEYS=("white_early_sq","white_late_sq","other_early_sq","other_late_sq")
FLOOR=.01
MIN_TAXA=100
MIN_GENERA=40
BOOT=4999
SEED=20261210
PARENT_SHA="415f2fffe042730c72b77a8c3fbfaa47c3004145a765f6ad974e23c2c2704894"

def components(a,b):
    old=contrasts(a,b)
    i,j=np.triu_indices(len(a),1)
    x=a[i]-a[j];y=b[i]-b[j]
    q=one_vs_rest_contrast(a.shape[1])
    wx=.5*(x@q)**2;wy=.5*(y@q)**2
    rx=old[:,1]-wx;ry=old[:,2]-wy
    assert min(rx.min(),ry.min())>=-1e-12
    return np.column_stack([old,wx,wy,np.maximum(0,rx),np.maximum(0,ry)])

def matched(g1,g2):
    def agg(g):
        a=g.groupby(["ix","iy","month","year"],sort=True)[COLS].mean().reset_index()
        return a.groupby(["ix","iy","month"],sort=True)[COLS].mean().reset_index()
    j=agg(g1).merge(agg(g2),on=["ix","iy","month"],suffixes=("_early","_late"),validate="one_to_one")
    pieces=[];cells=set();n_pairs=0;ds=[]
    for _,h in j.groupby("month",sort=True):
        if len(h)<2:continue
        cells.update(zip(h.ix,h.iy));i,k=np.triu_indices(len(h),1);n_pairs+=len(i)
        geo=h[["ix","iy"]].to_numpy(float)
        ds.append(float(np.mean(np.linalg.norm(geo[i]-geo[k],axis=1))*100))
        vals=[]
        for ks in (CAT,PAL):
            vals.append(components(h[[k+"_early" for k in ks]].to_numpy(float),
                                  h[[k+"_late" for k in ks]].to_numpy(float)).mean(axis=0))
        pieces.append(np.concatenate(vals))
    base={"matched_cell_months":len(j),"months_with_pairs":len(pieces),
          "distinct_matched_cells":len(cells),"pairs_descriptive":n_pairs,
          "eligible":len(cells)>=MIN_CELLS and n_pairs>=MIN_PAIRS}
    if not base["eligible"]:return base
    names=[f"{k}_{v}" for k in KINDS for v in BASE_KEYS+EXTRA_KEYS]
    a=np.stack(pieces).mean(0)
    assert np.isfinite(a).all()
    return base|dict(zip(names,map(float,a)))|{"mean_cell_distance_km_projected":float(np.mean(ds))}

def axis_fields(r,k):
    w=r[k+"_white_cross"];o=r[k+"_other_cross"]
    wa=(r[k+"_white_early_sq"]+r[k+"_white_late_sq"])/2
    oa=(r[k+"_other_early_sq"]+r[k+"_other_late_sq"])/2
    assert abs(w)<=wa+1e-10 and abs(o)<=oa+1e-10
    assert np.isclose(wa+oa,(r[k+"_early_sq"]+r[k+"_late_sq"])/2,atol=1e-12)
    s={"white_opportunity":wa,"other_opportunity":oa,
       "both_axes_supported":bool(wa>=FLOOR and oa>=FLOOR)}
    if s["both_axes_supported"]:
        s.update(white_relative=w/wa,other_relative=o/oa,relative_difference=w/wa-o/oa)
    return {k+"_"+x:y for x,y in s.items()}

def bootstrap_means(t,col,quantiles):
    groups=[h[col].to_numpy(float) for _,h in t.groupby("genus",sort=True)]
    sums=np.array([x.sum() for x in groups]);n=np.array([len(x) for x in groups])
    rng=np.random.default_rng(SEED)
    z=rng.integers(0,len(groups),size=(BOOT,len(groups)))
    means=sums[z].sum(1)/n[z].sum(1)
    return np.quantile(means,quantiles).tolist()

def axis_summary(t,k):
    z=t[t[k+"_both_axes_supported"]].copy()
    n=len(z);ng=z.genus.nunique()
    keys=["white_cross","other_cross","white_opportunity","other_opportunity"]
    pooled={q:float(t[k+"_"+q].mean()) for q in keys}
    pooled["white_share_of_mean_cross_product"]=pooled["white_cross"]/(pooled["white_cross"]+pooled["other_cross"])
    pooled["white_share_of_mean_opportunity"]=pooled["white_opportunity"]/(pooled["white_opportunity"]+pooled["other_opportunity"])
    out={"parent_taxa":len(t),"all_parent_descriptive":pooled,
         "taxa_both_axes":n,"genera_both_axes":int(ng),"family2_difference_interval":None,
         "status":"estimable_exploratory" if n>=MIN_TAXA and ng>=MIN_GENERA else "insufficient_axis_support"}
    for q in keys+["white_relative","other_relative","relative_difference"]:
        out["matched_mean_"+q]=float(z[k+"_"+q].mean()) if n else None
    out["positive_difference_taxa"]=int((z[k+"_relative_difference"]>0).sum()) if n else 0
    if out["status"]=="estimable_exploratory":
        out["family2_difference_interval"]=bootstrap_means(z,k+"_relative_difference",[.0125,.9875])
    return out

def three_split(g):
    # Whole observed years, >=2 distinct years/period, 40:30:30 count target.
    cnt=g.groupby("year",sort=True).size()
    n=len(cnt);c=np.r_[0,np.cumsum(cnt.to_numpy())];total=c[-1]
    opts=[]
    for i in range(2,n-3):
        for j in range(i+2,n-1):
            a,b,d=c[i],c[j]-c[i],total-c[j]
            if a<20 or b<10 or d<10:continue
            err=float(np.sum((np.array([a,b,d])/total-np.array([.4,.3,.3]))**2))
            opts.append((err,i,j))
    if not opts:return None
    _,i,j=min(opts)
    return int(cnt.index[i-1]),int(cnt.index[j-1])

def calibration(g):
    cuts=three_split(g)
    if cuts is None:return {"status":"insufficient_three_era_counts"}
    u,v=cuts;a=g[g.year<=u];b=g[(g.year>u)&(g.year<=v)];c=g[g.year>v]
    assert min(a.year.nunique(),b.year.nunique(),c.year.nunique())>=2
    assert a.year.max()<b.year.min()<=b.year.max()<c.year.min()
    assert set(a.observation_id).isdisjoint(b.observation_id) and set(a.observation_id).isdisjoint(c.observation_id) and set(b.observation_id).isdisjoint(c.observation_id)
    base={"cut1":u,"cut2":v,"calibration_n":len(a),"middle_n":len(b),"late_n":len(c)}
    # Source W uses deterministic two-means on sqrt compositions, but the
    # unit displacement itself is in the normalized original palette space.
    p=a[PAL].to_numpy(float)**2
    assert np.allclose(p.sum(1),1,atol=1e-12)
    try:fit=two_mode_axis(p)
    except ValueError:return base|{"status":"zero_calibration_displacement"}
    if fit.minor_fraction<.1:return base|{"status":"small_calibration_mode"}
    W=float((fit.unit_axis@one_vs_rest_contrast(9))**2)
    assert 0<=W<=1+1e-12
    # Half mean squared pair distance among *calibration* observations.
    z=np.sqrt(p);disp=float(np.sum((z-z.mean(0))**2)/(len(z)-1))
    base.update(W=min(W,1.),calibration_dispersion=disp,calibration_minor_fraction=fit.minor_fraction)
    r=matched(b,c)
    if not r["eligible"]:return base|{"status":"insufficient_later_matched_geography"}
    den=(r["continuous_early_sq"]+r["continuous_late_sq"])/2
    if den<FLOOR:return base|{"status":"insufficient_later_total_opportunity"}
    y=r["continuous_cross"]/den
    assert abs(y)<=1+1e-10
    return base|{"status":"estimable","later_alignment":y,"later_cross":r["continuous_cross"],
        "later_opportunity":den,"later_pairs":r["pairs_descriptive"],
        "later_cells":r["distinct_matched_cells"],"later_mean_distance_km_projected":r["mean_cell_distance_km_projected"],
        "later_year_gap":float(c.year.mean()-b.year.mean())}

def moderation(t):
    counts={str(k):int(v) for k,v in t.status.value_counts().items()}
    e=t[t.status.eq("estimable")].copy()
    n=len(e);ng=int(e.genus.nunique())
    res={"taxa":n,"genera":ng,"eligibility_counts":counts,"slope_per_W_point1":None,
         "interval95":None,"valid_bootstrap":0}
    if n<MIN_TAXA or ng<MIN_GENERA:return res|{"status":"insufficient_calibration_support"}
    # Fixed nuisance specification: observation support, spatial separation,
    # elapsed time and the independent calibration dispersion.
    Z=np.column_stack([np.log(e.calibration_n),np.log(np.minimum(e.middle_n,e.late_n)),
        np.log(e.later_pairs),np.log1p(e.later_mean_distance_km_projected),
        e.later_year_gap,e.calibration_dispersion])
    sd=Z.std(0)
    if np.any(sd<=1e-12):return res|{"status":"constant_nuisance"}
    Z=(Z-Z.mean(0))/sd
    X=np.column_stack([np.ones(n),(e.W.to_numpy(float)-e.W.mean())/.1,Z])
    y=e.later_alignment.to_numpy(float)
    def fit(xx,yy):
        a,_,rank,_=np.linalg.lstsq(xx,yy,rcond=None)
        return float(a[1]) if rank==xx.shape[1] else None
    b=fit(X,y)
    if b is None:return res|{"status":"rank_failure"}
    groups=[np.flatnonzero(e.genus.to_numpy()==g) for g in sorted(e.genus.unique())]
    rng=np.random.default_rng(SEED+1);draw=[]
    for _ in range(BOOT):
        ii=np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))])
        v=fit(X[ii],y[ii])
        if v is not None:draw.append(v)
    res.update(slope_per_W_point1=b,valid_bootstrap=len(draw),mean_W=float(e.W.mean()),
               mean_later_alignment=float(y.mean()),unadjusted_pearson=float(np.corrcoef(e.W,y)[0,1]))
    if len(draw)<.95*BOOT:return res|{"status":"unstable_bootstrap"}
    return res|{"status":"estimable_exploratory","interval95":np.quantile(draw,[.025,.975]).tolist()}

def selftest():
    a=np.array([[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    z=components(a,a)
    assert np.allclose(z[:,0],z[:,1]) and np.allclose(z[:,3],z[:,5])
    assert np.allclose(z[:,4],z[:,7])
    assert np.allclose(z[:,1],z[:,5]+z[:,7])
    assert np.allclose(z[:,2],z[:,6]+z[:,8])
    b=np.array([[1.,0.],[0.,1.]])
    z=components(b,b[::-1])
    assert np.isclose(z[0,3],-1.) and np.isclose(z[0,5],1.)
    r=pd.DataFrame({"year":np.repeat(np.arange(2000,2010),5)})
    assert three_split(r)==(2003,2006)
    assert three_split(r[r.year<2006]) is None
    print("FCP_AXIS_REALIZATION_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest();a.out.mkdir(parents=True,exist_ok=True)
    assert sha(a.photos)==PHOTO_SHA and sha(a.parent/"species_persistence.csv")==PARENT_SHA
    prev=pd.read_csv(a.parent/"species_persistence.csv");prev=prev[prev.eligible].set_index("species")
    assert len(prev)==1332 and prev.genus.nunique()==680 and int(prev.pairs_descriptive.sum())==10647
    raw,d=load_original(a.photos)
    names=raw[["inat_taxon_id","species"]].drop_duplicates()
    assert len(names)==4475 and names.species.is_unique
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    q["year"]=q.date.dt.year.astype(int);q["month"]=q.date.dt.month.astype(int)
    xx,yy=xy(q.latitude,q.longitude);q["ix"]=np.floor(xx/100000).astype(int);q["iy"]=np.floor(yy/100000).astype(int)
    for k,label in zip(CAT,PHOTO_LABELS):q[k]=q.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):q[k]=np.sqrt(np.array([x[i] for x in q.palette_norm9]))
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=q[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    bad=conflict[conflict.gt(1)].index
    q=q.loc[~q.observation_id.isin(bad)].copy()
    obs=q.groupby(["observation_id"]+key,sort=True)[COLS].mean().reset_index()
    assert obs.observation_id.is_unique and len(obs)==227107
    rows=[];cal=[];err=0.
    for sp,g in obs.groupby("species",sort=True):
        identity={"species":sp,"genus":sp.split()[0]}
        if sp in prev.index:
            old=prev.loc[sp];cut=year_split(g);assert cut==int(old.cut_year)
            r=matched(g[g.year<=cut],g[g.year>cut]);assert r["eligible"]
            for k in ["matched_cell_months","months_with_pairs","distinct_matched_cells","pairs_descriptive"]:
                assert r[k]==old[k],(sp,k)
            for k in KINDS:
                for s in BASE_KEYS:
                    d1=abs(r[k+"_"+s]-float(old[k+"_"+s]));err=max(err,d1)
                    assert d1<1e-10,(sp,k,s,d1)
                r.update(axis_fields(r,k))
            rows.append(identity|r)
        cal.append(identity|calibration(g))
    t=pd.DataFrame(rows);assert len(t)==1332 and t.genus.nunique()==680
    c=names.merge(pd.DataFrame(cal),on="species",how="left",validate="one_to_one")
    c["status"]=c.status.fillna("no_classified_observations")
    assert len(c)==4475 and c.inat_taxon_id.is_unique
    c["parent_eligible"]=c.species.isin(prev.index)
    result={"stage":"Relative temporal realization of colour axes and disjoint-era geometry moderation",
        "photo_sha256":PHOTO_SHA,"parent_species_ledger_sha256":PARENT_SHA,
        "parent_reproduced_taxa":len(t),"parent_max_absolute_error":err,
        "axis_comparison":{k:axis_summary(t,k) for k in KINDS},
        "calibration_moderation":moderation(c),
        "scope":"Exploratory same-source follow-up. Axis contrast uses same 1332 parent species and exact month/cell/era weighting. Orthogonal white/rest projection in the original outcome spaces (four one-hot and square-root nine palette); signed cross-product divided by arithmetic mean of same-era squared displacements; require both components >=.01 on same species. Paired equal-species white-minus-other differences, approximate family-two genus bootstrap if >=100 taxa and >=40 genera. Separate colour-blind three-era count split on all taxa; calibration W from first era, later matched normalized continuous recurrence from the next two; W coefficient per +.1 conditional on fixed nuisance support, genus bootstrap. No common-genus/geographic independent replication, no inference of genetic variance, pigment biochemistry, selection or causal decoupling. Null interval is not equivalence. Calibration W and Hellinger-space white projection are distinct measures. No threshold tuning."}
    t.to_csv(a.out/"species_axis_recurrence.csv",index=False);c.to_csv(a.out/"three_era_calibration_4475.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_AXIS_REALIZATION_COMPLETE",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
