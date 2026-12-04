#!/usr/bin/env python3
"""Native-population pollinator contribution and FCP macroecology.
Use the author-reported bounded combined PC, not self-compatibility, and
do not infer pollinator dependence from flower shape. Exact species names;
population-equal aggregation, then one equally weighted species row.
"""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from fcp4475_growth_form_lifecycle_20261128 import load,BASE,THERMAL,orth

SOURCE_SHA="38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a"
ZIP_SHA="7483695acee69375a5f7461b5370afee878bbbea40b5a2abd486b041ce0ef1e7"
SOURCE_FILE="S3_pc_publish.csv"
BOOT=9999
FAMILY=14
SEED=20261204

def sha(b):return hashlib.sha256(b).hexdigest()

def read_source(path):
    b=path.read_bytes();assert sha(b)==ZIP_SHA
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=[n for n in z.namelist() if Path(n).name==SOURCE_FILE]
        assert len(names)==1
        data=z.read(names[0]);assert sha(data)==SOURCE_SHA
    d=pd.read_csv(io.BytesIO(data),encoding="latin-1",low_memory=False)
    assert len(d)==1528 and d["pc.unique.number"].is_unique
    assert d["genus.species"].nunique()==1174
    assert d["pc.comb.r"].notna().all() and d["pc.comb.r"].between(0,1).all()
    assert d.alien.value_counts().to_dict()=={"native":1459,"alien":69}
    return d

def metadata(out):
    # Read the author's published metadata, using only the exact v1 record.
    r=requests.get("https://api.figshare.com/v2/articles/14607882/versions/1",timeout=(10,40));r.raise_for_status()
    m=r.json();assert m["id"]==14607882 and m["version"]==1
    files={}
    for n,fid in [("S1_README.md",28041720),("S4_pc_metadata.csv",28041729)]:
        ff=[x for x in m["files"] if x["name"]==n and x["id"]==fid];assert len(ff)==1
        f=ff[0];u=f.get("download_url") or f.get("downloadUrl");assert u.startswith("https://")
        r=requests.get(u,timeout=(10,40));r.raise_for_status();b=r.content
        assert len(b)==f["size"]
        md=f.get("computed_md5") or f.get("supplied_md5")
        if md:assert hashlib.md5(b).hexdigest()==md
        (out/n).write_bytes(b)
        files[n]={"sha256":sha(b),"md5":md,"bytes":len(b)}
        txt=b.decode("latin-1")
        lines=[l for l in txt.splitlines() if any(k in l.lower() for k in ("pc.comb.r","flower.specialised","number.poll.groups.8.cats","taxon.population.code","genus.species"))]
        print("FCP_PC_METADATA",n,json.dumps(lines),flush=True)
        if n=="S4_pc_metadata.csv":
            assert "pc.comb.r" in txt
            files[n]["relevant_lines"]=lines
    return files

def build(raw,d):
    r=raw.copy()
    r["species"]=r["genus.species"].str.replace("_"," ",regex=False).str.strip()
    r["pc_family"]=r["TPL.family"].str.strip().replace({"Compositae":"Asteraceae","Leguminosae":"Fabaceae"})
    r["pc_genus"]=r.species.str.split().str[0]
    r["pc"]=r["pc.comb.r"].astype(float)
    r["pc_pop"]=r["taxon.population.code"]
    # Audit selected fecundity-specific values against the combined field;
    # author-provided combined PC remains the exposure, not a new formula.
    selected=[]
    for row in r.to_dict("records"):
        selected.append(row["pc."+str(row["pc.comb.fec.var"])+".r"])
    selected=np.asarray(selected,float)
    valid=np.isfinite(selected)
    clamp=np.clip(selected[valid],0,1)
    agreement=np.isclose(clamp,r.pc.to_numpy()[valid],atol=1e-8,rtol=0)
    audit={"selected_component_finite":int(valid.sum()),"selected_clamped_matches_combined":int(agreement.sum()),
           "selected_clamped_disagrees_combined":int((~agreement).sum()),
           "component_missing":int((~valid).sum())}
    n=r.loc[r.alien.eq("native")&r.species.str.fullmatch(r"[A-Z][A-Za-z.-]+ [a-z][A-Za-z.-]+")].copy()
    rows=[];reject=[]
    for sp,g in n.groupby("species",sort=True):
        if g.pc_family.nunique()!=1 or g.pc_family.iloc[0]=="":
            reject.append({"species":sp,"reason":"source_family_conflict"});continue
        # The source functional group/life-history labels are nuisance
        # covariates, not surrogates for PC. Preserve inconsistencies.
        gf=sorted(set(g.gf.dropna()));lh=sorted(set(g.lh.dropna()))
        shape=sorted(set(g["flower.specialised"].dropna()))
        guild=g["number.poll.groups.8.cats"].dropna()
        by=g.groupby("pc_pop").pc.mean()
        rows.append({"species":sp,"pc_family":g.pc_family.iloc[0],
          "pc_genus":g.pc_genus.iloc[0],"pc":float(by.mean()),"pc_min_population":float(by.min()),
          "pc_max_population":float(by.max()),"pc_native_records":len(g),"pc_populations":len(by),
          "pc_gf":gf[0] if len(gf)==1 else "unknown_or_variable",
          "pc_lh":lh[0] if len(lh)==1 else "unknown_or_variable",
          "pc_morphology":shape[0] if len(shape)==1 and shape[0] in ("s","g") else "unknown_or_variable",
          "pc_guild_n":float(guild.iloc[0]) if len(guild) and guild.nunique()==1 else np.nan})
    q=pd.DataFrame(rows)
    assert q.species.is_unique and q.pc.between(0,1).all()
    x=d.merge(q,on="species",how="left",validate="one_to_one")
    assert len(x)==4475 and x.inat_taxon_id.is_unique
    m=x[x.pc.notna()].copy();assert m.genus.eq(m.pc_genus).all()
    cov={"source_records":len(raw),"source_species":int(raw["genus.species"].nunique()),
         "native_records":int(raw.alien.eq("native").sum()),"native_binomial_records":len(n),
         "native_species_before_family_check":int(n.species.nunique()),"native_species":len(q),
         "rejected_family_conflicts":reject,"exact_fcp_matches":len(m),
         "fcp_matched_families":int(m.pc_family.nunique()),"fcp_matched_genera":int(m.genus.nunique()),
         "fcp_matched_pc_mean":float(m.pc.mean()) if len(m) else None,
         "fcp_matched_pc_zero":int(m.pc.eq(0).sum()),"fcp_matched_pc_one":int(m.pc.eq(1).sum()),
         "fcp_matched_multiple_populations":int(m.pc_populations.gt(1).sum()),
         "fcp_matched_morphology_counts":m.pc_morphology.value_counts().to_dict(),
         "fcp_matched_guild_n_nonmissing":int(m.pc_guild_n.notna().sum()),
         "source_combined_pc_component_audit":audit}
    return x,cov

def support(x):
    return {"species":len(x),"genera":int(x.genus.nunique()),"families":int(x.pc_family.nunique()),
            "pc_sd":float(x.pc.std(ddof=0)) if len(x) else None,
            "pc_zero":int(x.pc.eq(0).sum()),"pc_one":int(x.pc.eq(1).sum())}

def fit(x,outcome,base,interaction,seed):
    # Only families with actual within-family PC variation provide
    # identification. Fixed source-family intercepts and, for spatial
    # outcomes, family-specific thermal slopes.
    spread=x.groupby("pc_family").pc.transform(lambda z:z.max()-z.min())
    x=x.loc[spread.gt(1e-8)].copy()
    s=support(x);n=len(x);G=s["genera"]
    if n<50 or G<20 or s["families"]<5 or s["pc_sd"]<.05:
        return {"status":"insufficient_support","support":s}
    A=x[base].to_numpy(float);assert np.isfinite(A).all()
    sd=A.std(axis=0);A=(A-A.mean(0))/np.where(sd>1e-10,sd,1)
    factors=pd.get_dummies(x[["cohort","pc_family","pc_gf","pc_lh"]],drop_first=True,dtype=float).to_numpy()
    Z=np.column_stack([np.ones(n),A,factors])
    T=(x.pc.to_numpy(float)-x.pc.mean())[:,None]
    names=["pc_difference_per_unit"]
    if interaction:
        f=pd.get_dummies(x.pc_family,drop_first=True,dtype=float).to_numpy()
        thermal=A[:,base.index(THERMAL)]
        if sd[base.index(THERMAL)]<=1e-10:return {"status":"constant_thermal_partition","support":s}
        Z=np.column_stack([Z,f*thermal[:,None]])
        T=np.column_stack([T,T[:,0]*thermal])
        names.append("pc_x_thermal_per_unit_pc_per_sd_thermal")
        s["thermal_partition_sd"]=float(sd[base.index(THERMAL)])
    Q=orth(Z)
    W=T-Q@(Q.T@T);y=x[outcome].to_numpy(float);y=y-Q@(Q.T@y)
    k=W.shape[1]
    if n-Q.shape[1]-k<25 or np.linalg.matrix_rank(W)<k or np.linalg.cond(W)>1e8:
        return {"status":"insufficient_residual_df_or_target_rank","support":s,"nuisance_rank":Q.shape[1],"target_rank":int(np.linalg.matrix_rank(W))}
    inv=np.linalg.inv(W.T@W);b=inv@(W.T@y)
    e=y-W@b
    lev=np.sum(Q*Q,axis=1)+np.einsum("ni,ij,nj->n",W,inv,W)
    assert np.max(lev)<=1+1e-7
    # Same fixed-design whole-genus wild-score HC2 procedure as prior FCP.
    e=e/np.sqrt(np.maximum(1-lev,1e-8))
    codes,_=pd.factorize(x.genus,sort=True);scores=np.zeros((G,k))
    np.add.at(scores,codes,W*e[:,None])
    influence=(scores@inv)*np.sqrt(G/(G-1))
    rng=np.random.default_rng(seed);bs=[]
    for start in range(0,BOOT,250):
        B=min(250,BOOT-start)
        bs.append(b+(2*rng.integers(0,2,size=(B,G))-1)@influence)
    bs=np.concatenate(bs)
    ci=np.quantile(bs,[.025,.975],axis=0);sim=np.quantile(bs,[.025/FAMILY,1-.025/FAMILY],axis=0)
    return {"status":"estimable","support":s,"nuisance_rank":Q.shape[1],"residual_df":n-Q.shape[1]-k,
            "pc_mean":float(x.pc.mean()),"bootstrap":BOOT,
            "effects":{name:{"coefficient":float(b[i]),"marginal95":ci[:,i].tolist(),"bonferroni14_approx95":sim[:,i].tolist()} for i,name in enumerate(names)}}

def analyze(x):
    d=x[x.env_n.ge(20)&x.env_cells.ge(5)&x.colour_valid_n.ge(20)].copy()
    sp=d[d.repeated5.eq(True)].dropna(subset=[f"{k}_{r}" for r in (50,250) for k in ("thermal_partition","moisture_partition","colour_partition")])
    assert len(d)==4333 and len(sp)==1258
    extra=["env_near_fraction_250","colour_near_fraction_250",THERMAL,"moisture_partition_250"]
    a=d[d.pc.notna()].dropna(subset=BASE+["colour_D","hellinger_D","white_fraction"])
    b=sp[sp.pc.notna()].dropna(subset=BASE+extra+["colour_D","hellinger_D","colour_partition_250","hellinger_partition_250"])
    tests={}
    for i,(y,q,base,interaction) in enumerate([
      ("colour_D",a,BASE,False),("hellinger_D",a,BASE,False),("white_fraction",a,BASE,False),
      ("colour_partition_250",b,BASE+extra+["colour_D"],True),
      ("hellinger_partition_250",b,BASE+extra+["hellinger_D"],True)]):
        tests[y]={}
        for j,reg in enumerate(("without_classifiable_count","with_classifiable_count")):
            z=[v for v in base if reg=="with_classifiable_count" or v!="colour_valid_n"]
            tests[y][reg]=fit(q,y,z,interaction,SEED+10*i+j)
        assert tests[y]["without_classifiable_count"]["support"]==tests[y]["with_classifiable_count"]["support"]
    return {"full_eligible_diversity":len(d),"full_eligible_spatial":len(sp),
            "matched_diversity_before_family_restriction":support(a),
            "matched_spatial_before_family_restriction":support(b),"tests":tests}

def main():
    p=argparse.ArgumentParser()
    for k in ("intake","landscape","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    meta=metadata(a.out)
    raw=read_source(a.intake);d=load(a.landscape)
    x,cov=build(raw,d)
    j={"stage":"Exploratory direct pollinator contribution vs frozen FCP photo-colour geography",
       "source_article_doi":"10.1126/sciadv.abd3524","source_data_doi":"10.6084/m9.figshare.14607882.v1",
       "source_sha256":SOURCE_SHA,"source_intake_zip_sha256":ZIP_SHA,
       "source_metadata":meta,"primary_family":FAMILY,"coverage":cov,**analyze(x),
       "scope":"Native source populations only; equal source-population PC (published combined bounded ratio) within exact species name. No morph-specific exclusion effect, no causal claim about colour or pollinator availability. Source species traits cannot identify within-species population dependence differences; experiment sites not necessarily FCP photo sites. Family intercept and family-specific thermal slopes; conditional genus wild-score intervals, not phylogenetic control. Source growth form/life history nuisance labels; retain unknown/variable. Fixed common support, with/without classified-photo count; both retain original >=20 colour gate. Family-of-14 approximate intervals for all planned tests, including insufficient-support cases. Morphological specialization and guild count only coverage, not yet fitted. No observer split or new photo measurements."}
    x[["inat_taxon_id","species","genus","pc_family","pc","pc_min_population","pc_max_population","pc_native_records","pc_populations","pc_gf","pc_lh","pc_morphology","pc_guild_n"]].to_csv(a.out/"pc_join_4475.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_PC_MACROECOLOGY_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
