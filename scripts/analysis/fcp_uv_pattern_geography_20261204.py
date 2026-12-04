#!/usr/bin/env python3
"""Independent geography of measured UV-absorbing petal area, plus FCP taxon join.
No ozone model, no assumption that UVP equals visible colour or separate organ scores.
"""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import spearmanr

ZIP_SHA="cee93e880ce3dcb9a9617efdad9f617e849e462fe14310133effda2eebb18760"
BOOK_SHA="cfcbf56ab0a9753b20cfa31d94c89aff58691b8f38036306d453a8678ee4d71e"
LEDGER_SHA="23d3daadc9799c2e7b5867d54ccc1ed98369ba79a81b72dc7f831e5197e63c49"
BOOK="Koski_et_al._Current_Biology_Data.xlsx"
RADIUS=50.
MIN_PAIRS=5
BOOT=4999
SEED=20261204

def sha(b):return hashlib.sha256(b).hexdigest()
def pairs(g):
    u,v=np.triu_indices(len(g),1)
    lat=np.deg2rad(g.Latitude.to_numpy(float));lon=np.deg2rad(g.Longitude.to_numpy(float))
    h=np.sin((lat[u]-lat[v])/2)**2+np.cos(lat[u])*np.cos(lat[v])*np.sin((lon[u]-lon[v])/2)**2
    dist=6371.0088*2*np.arcsin(np.sqrt(np.clip(h,0,1)))
    diff=np.abs(g.UVP.to_numpy(float)[u]-g.UVP.to_numpy(float)[v])
    return u,v,dist,diff
def summarize_species(g):
    u,v,d,delta=pairs(g)
    near=d<=RADIUS
    out={"n_records":len(g),"uvp_mean":float(g.UVP.mean()),"uvp_sd":float(g.UVP.std(ddof=0)),
         "uvp_mean_abs_pair_difference":float(delta.mean()) if len(delta) else None,
         "n_near_all":int(near.sum()),"n_far_all":int((~near).sum())}
    out["unadjusted_far_minus_near"]=float(delta[~near].mean()-delta[near].mean()) if near.sum()>=MIN_PAIRS and (~near).sum()>=MIN_PAIRS else None
    month=g.MonthQuant.to_numpy(int);year=g.Year.to_numpy(int)
    gap=np.abs(year[u]-year[v]);sm=(month[u]==month[v])&(gap<=10)
    stratum=month[u]*3+np.select([gap==0,gap<=5],[0,1],default=2)
    # Match pair temporal support without using UVP: same calendar month,
    # year gap 0/1–5/6–10. Weight common strata by smaller pair count.
    supported=[];counts=[0,0];w=[];near_means=[];far_means=[]
    for k in np.unique(stratum[sm]):
        a=sm&(stratum==k)&near;b=sm&(stratum==k)&~near
        n,m=int(a.sum()),int(b.sum())
        if not n or not m:continue
        counts[0]+=n;counts[1]+=m
        w.append(min(n,m));near_means.append(float(delta[a].mean()));far_means.append(float(delta[b].mean()))
        supported.append({"month":int(k//3),"year_gap_bin":int(k%3),"near_pairs":n,"far_pairs":m})
    out["matched_temporal_near_pairs"]=counts[0];out["matched_temporal_far_pairs"]=counts[1]
    out["common_temporal_strata"]=len(supported)
    if min(counts)>=MIN_PAIRS:
        a=float(np.average(near_means,weights=w));b=float(np.average(far_means,weights=w))
        out.update(matched_near_absdiff=a,matched_far_absdiff=b,matched_far_minus_near=b-a)
    else:out.update(matched_near_absdiff=None,matched_far_absdiff=None,matched_far_minus_near=None)
    return out

def cluster_summary(df,key):
    z=df[df[key].notna()].copy()
    out={"species":len(z),"genera":z.genus.nunique(),"mean":None,"median":None,"positive":None,"bootstrap95":None}
    if z.empty:return out
    val=z[key].to_numpy(float)
    out.update(mean=float(val.mean()),median=float(np.median(val)),positive=int((val>0).sum()),negative=int((val<0).sum()),zero=int((val==0).sum()))
    if out["genera"]>=10:
        rng=np.random.default_rng(SEED)
        blocks=[g[key].to_numpy(float) for _,g in z.groupby("genus")]
        draws=[float(np.concatenate([blocks[i] for i in rng.integers(len(blocks),size=len(blocks))]).mean()) for _ in range(BOOT)]
        out["bootstrap95"]=[float(v) for v in np.quantile(draws,[.025,.975])]
        out["bootstrap_draws"]=BOOT
    return out
def cross(df,x,y):
    q=df[[x,y]].apply(pd.to_numeric,errors="coerce").dropna()
    q=q[np.isfinite(q).all(axis=1)]
    return {"species":len(q),"spearman_descriptive":float(spearmanr(q[x],q[y]).statistic) if len(q)>=10 and q[x].nunique()>1 and q[y].nunique()>1 else None}
def main():
    p=argparse.ArgumentParser()
    for k in ("intake","ledger","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.intake.read_bytes())==ZIP_SHA and sha(a.ledger.read_bytes())==LEDGER_SHA
    with zipfile.ZipFile(a.intake) as z:
        names=[n for n in z.namelist() if Path(n).name==BOOK];assert len(names)==1
        b=z.read(names[0]);assert sha(b)==BOOK_SHA
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    meta={str(k).strip():str(v) for k,v in w["Header Descriptions"].iter_rows(min_row=2,max_col=2,values_only=True) if k is not None}
    print("FCP_UVP_SOURCE_DICTIONARY",json.dumps(meta,allow_nan=False),flush=True)
    assert "UVP" in meta
    w.close()
    raw=pd.read_excel(io.BytesIO(b),sheet_name="Spatiotemp and Clim Mod Data",engine="openpyxl")
    raw.columns=raw.columns.str.strip()
    assert {"Genus","Species","UVP","Latitude","Longitude","Year","MonthQuant","PROJECT_ID","Symmetry"}<=set(raw)
    raw["genus"]=raw.Genus.astype(str).str.strip()
    raw["species"]=raw.genus+" "+raw.Species.astype(str).str.strip()
    raw["valid_name"]=raw.Genus.notna()&raw.Species.notna()&raw.genus.str.fullmatch(r"[A-Z][a-zA-Z-]+")&raw.Species.astype(str).str.strip().str.fullmatch(r"[a-z][a-z-]+")
    for k in ("UVP","Latitude","Longitude","Year","MonthQuant"):raw[k]=pd.to_numeric(raw[k],errors="coerce")
    uv=raw.UVP.dropna()
    # Source UVP is proportion. Do not rescale unsupported values.
    assert len(uv)>0 and uv.between(0,1).all(),("UVP outside proportion range",float(uv.min()),float(uv.max()))
    valid=raw.valid_name&raw.UVP.notna()&raw.Latitude.between(-90,90)&raw.Longitude.between(-180,180)&raw.Year.between(1941,2017)&raw.MonthQuant.between(1,12)&raw.Year.mod(1).eq(0)&raw.MonthQuant.mod(1).eq(0)&raw.PROJECT_ID.notna()
    # Exclude ambiguous duplicate project IDs entirely, not choose by UVP.
    dup=raw.PROJECT_ID.notna()&raw.PROJECT_ID.duplicated(keep=False)
    d=raw.loc[valid&~dup].copy()
    assert d.PROJECT_ID.is_unique
    print("FCP_UVP_SOURCE_SUPPORT",json.dumps({"raw_rows":len(raw),"valid_uvp":int(raw.UVP.notna().sum()),"valid_geo_date_name":int(valid.sum()),"duplicate_project_id_rows":int(dup.sum()),"analysis_rows":len(d),"species":int(d.species.nunique()),"species_counts":{k:int(v) for k,v in d.species.value_counts().items()}},allow_nan=False),flush=True)
    rows=[]
    for name,g in d.groupby("species",sort=True):
        rows.append({"species":name,"genus":g.genus.iloc[0],"symmetry_source_codes":";".join(sorted(set(g.Symmetry.dropna().astype(str)))),**summarize_species(g)})
    q=pd.DataFrame(rows)
    ledger=pd.read_csv(a.ledger,usecols=["species","inat_taxon_id","n_classified_photo","D_photo_pairwise_unbiased","global_vs_local_50km_colour_mismatch_delta","p_white_photo_label"],low_memory=False)
    assert len(ledger)==4475 and ledger.inat_taxon_id.is_unique and ledger.species.is_unique
    m=q.merge(ledger,on="species",how="left",validate="one_to_one")
    exact=m[m.inat_taxon_id.notna()]
    result={"source_zip_sha256":ZIP_SHA,"source_workbook_sha256":BOOK_SHA,"fcp_ledger_sha256":LEDGER_SHA,
       "source_dictionary":meta,"source_rows":len(raw),"source_named_taxa":int(raw.loc[raw.valid_name,"species"].nunique()),
       "source_finite_uvp_rows":int(raw.UVP.notna().sum()),"source_uvp_range":[float(uv.min()),float(uv.max())],
       "source_year_range":[float(raw.Year.min()),float(raw.Year.max())],
       "valid_before_duplicate_exclusion":int(valid.sum()),"duplicate_project_id_rows":int(dup.sum()),
       "analysis_rows":len(d),"analysis_taxa":len(q),"analysis_genera":int(q.genus.nunique()),
       "analysis_scope":"All valid records in public workbook within the published date interval; not assumed to reproduce original paper's 1238 records/42 taxa analysis filter. UVP may include categorical 0/1 scoring in source.",
       "primary_matched_temporal":cluster_summary(q,"matched_far_minus_near"),
       "secondary_unadjusted":cluster_summary(q,"unadjusted_far_minus_near"),
       "exact_name_fcp_overlap":len(exact),"exact_name_fcp_overlap_species":exact.species.tolist(),
       "matched_species_uvp_primary":cluster_summary(exact,"matched_far_minus_near"),
       "cross_modal_descriptive":{
           "uvp_mean_abs_pair_difference_vs_photo_coarse_mismatch":cross(exact,"uvp_mean_abs_pair_difference","D_photo_pairwise_unbiased"),
           "uvp_matched_far_minus_near_vs_original_photo_geo_delta":cross(exact,"matched_far_minus_near","global_vs_local_50km_colour_mismatch_delta")},
       "species":json.loads(m.to_json(orient="records")),
       "scope":"Exploratory independent UVP spatial organization of public herbarium records, not direct paired petal/throat comparison, RGB validation, ozone attribution or same-phenotype replication. Compare absolute UVP differences within species; primary <=50 km vs >50 km same calendar month and <=10-year gap, common gap bins 0/1–5/6–10, weight by min pair count, >=5 near and far pairs per taxon. Secondary all-pair contrast. Species equal mean, genus cluster bootstrap only >=10 genera, conditional on selected taxa and pair support; pairs not independent. Exact-name FCP overlap, no synonyms inferred. Cross-modal associations descriptive only and different geographic/temporal sampling and response definitions. No observer split or pigment cost claim."}
    a.out.mkdir(parents=True,exist_ok=True)
    m.to_csv(a.out/"species_ledger.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_UVP_GEOGRAPHY_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
