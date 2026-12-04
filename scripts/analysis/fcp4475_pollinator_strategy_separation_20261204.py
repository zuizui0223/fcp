#!/usr/bin/env python3
"""Separate measured PC, morphological specialization and known guild breadth.

Rebuild the exact native-population join, reproduce the parent estimates,
and compare joint coefficients and nested descriptive partial R2 on identical
support. No inference of guilds from morphology; zero/unknown guilds are not
equated with one guild. Retain original FCP >=20 quality restriction.
"""
import argparse,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from fcp4475_pollinator_contribution_macroecology_20261204 import (
    read_source,build,fit as parent_fit,sha,load,BASE,orth,BOOT,SEED
)

PRIOR_ZIP="96dc0cf5fb36e567ff43238efdda12b675b6132448555888e7e5dfc0ec8b32ed"
OUTCOMES=("colour_D","hellinger_D","white_fraction")
REGIMES=("without_classifiable_count","with_classifiable_count")
# 2 exposures x 3 outcomes x 2 regimes plus 3 exposures x 3 x 2.
FAMILY=30
PC="pc"
M="morph_specialized"
S="guild_single"
TARGETS={"pc_morphology":[PC,M],"pc_morphology_guild":[PC,M,S]}
def member(z,name):
    p=[x for x in z.namelist() if Path(x).name==name]
    assert len(p)==1,(name,p)
    return z.read(p[0])
def support(q,cols):
    return {"species":len(q),"genera":int(q.genus.nunique()),"families":int(q.pc_family.nunique()),
        "pc_mean":float(q.pc.mean()) if len(q) else None,
        "pc_sd":float(q.pc.std(ddof=0)) if len(q) else None,
        "morphology_counts":q.pc_morphology.value_counts().to_dict(),
        "known_guild_counts":{str(k):int(v) for k,v in q.pc_guild_n.value_counts(dropna=False).items()},
        "variable_families":{c:int((q.groupby("pc_family")[c].nunique()>1).sum()) for c in cols}}
def fit(q,cols,outcome,base,seed):
    s=support(q,cols);n=len(q);G=s["genera"]
    # Do not shrink the model or loosen support after observing outcomes.
    if n<50 or G<20 or s["families"]<5 or s["pc_sd"]<.05 or min(s["variable_families"].values())<5:
        return {"status":"insufficient_support","support":s}
    for c in cols[1:]:
        if min(q[c].eq(0).sum(),q[c].eq(1).sum())<10:
            return {"status":"insufficient_binary_level_support","support":s}
    a=q[base].to_numpy(float);assert np.isfinite(a).all()
    sd=a.std(0);a=(a-a.mean(0))/np.where(sd>1e-10,sd,1.)
    factors=pd.get_dummies(q[["cohort","pc_family","pc_gf","pc_lh"]],drop_first=True,dtype=float).to_numpy()
    Z=np.column_stack([np.ones(n),a,factors]);Q=orth(Z)
    t=q[cols].to_numpy(float);assert np.isfinite(t).all()
    t=t-t.mean(0);W=t-Q@(Q.T@t)
    y=q[outcome].to_numpy(float);yr=y-Q@(Q.T@y)
    k=len(cols);df=n-Q.shape[1]-k
    if df<25 or np.linalg.matrix_rank(W)<k or np.linalg.cond(W)>1e8:
        return {"status":"insufficient_residual_df_or_target_rank","support":s,
                "nuisance_rank":Q.shape[1],"residual_df":df,"target_rank":int(np.linalg.matrix_rank(W))}
    inv=np.linalg.inv(W.T@W);b=inv@(W.T@yr)
    e=yr-W@b;rss=float(e@e);rss0=float(yr@yr)
    assert rss0>0 and rss<=rss0+1e-10
    partial={};single={}
    for i,c in enumerate(cols):
        keep=[j for j in range(k) if j!=i]
        Wm=W[:,keep];bm=np.linalg.lstsq(Wm,yr,rcond=None)[0];em=yr-Wm@bm;rm=float(em@em)
        partial[c]=float(max(0,rm-rss)/rm) if rm>0 else None
        single[c]=float((W[:,i]@yr)/(W[:,i]@W[:,i]))
    lev=np.sum(Q*Q,axis=1)+np.einsum("ni,ij,nj->n",W,inv,W)
    assert lev.max()<=1+1e-7
    codes,_=pd.factorize(q.genus,sort=True);scores=np.zeros((G,k))
    np.add.at(scores,codes,W*(e/np.sqrt(np.maximum(1-lev,1e-8)))[:,None])
    influence=(scores@inv)*np.sqrt(G/(G-1));rng=np.random.default_rng(seed);draw=[]
    for start in range(0,BOOT,250):
        B=min(250,BOOT-start)
        draw.append(b+(2*rng.integers(0,2,size=(B,G))-1)@influence)
    bs=np.concatenate(draw)
    ci=np.quantile(bs,[.025,.975],axis=0);sim=np.quantile(bs,[.025/FAMILY,1-.025/FAMILY],axis=0)
    # Descriptive leave-family-out coefficient signs. Preserve full-model
    # nuisance definitions, refit within the retained species; no new p-values.
    # Source families can share deeper ancestry, so this is not phylogenetic validation.
    loo=[]
    for f in sorted(q.pc_family.unique()):
        keep=q.pc_family.ne(f).to_numpy()
        Z1=Z[keep];T1=t[keep];Y1=y[keep];P=orth(Z1)
        V=T1-P@(P.T@T1);u=Y1-P@(P.T@Y1)
        if len(u)-P.shape[1]-k<25 or np.linalg.matrix_rank(V)<k or np.linalg.cond(V)>1e8:continue
        loo.append(np.linalg.lstsq(V,u,rcond=None)[0])
    lo=np.asarray(loo)
    return {"status":"estimable","support":s,"nuisance_rank":Q.shape[1],"residual_df":df,
        "bootstrap":BOOT,"joint_partial_R2_over_nuisance":float(max(0,rss0-rss)/rss0),
        "effects":{c:{"coefficient":float(b[i]),"marginal95":ci[:,i].tolist(),
              "bonferroni30_approx95":sim[:,i].tolist(),"single_exposure_same_support_coefficient":single[c],
              "drop_one_partial_R2":partial[c],"leave_family_out_range":([float(lo[:,i].min()),float(lo[:,i].max())] if len(lo) else None),
              "leave_family_out_same_sign_n":int((np.sign(lo[:,i])==np.sign(b[i])).sum()) if len(lo) else 0}
              for i,c in enumerate(cols)},"leave_family_out_estimable":len(lo),"leave_family_out_total":s["families"]}
def run(a):
    raw=read_source(a.intake);d=load(a.landscape);x,cov=build(raw,d)
    b=a.prior.read_bytes();assert sha(b)==PRIOR_ZIP
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        old=json.loads(member(z,"results.json"))
        led=pd.read_csv(io.BytesIO(member(z,"pc_join_4475.csv")))
        md=member(z,"S4_pc_metadata.csv")
        assert sha(md)=="ecd043f8f5b6def23ff3c6ec568446604a016a9e6ac9cdf25823cb0ac45d9194"
    assert old["coverage"]==cov and len(led)==4475
    k=list(led.columns)
    # Compare the full earlier 4,475-taxon join, not merely its totals.
    pd.testing.assert_frame_equal(x[k].reset_index(drop=True),led.reset_index(drop=True),
                                  check_dtype=False,rtol=1e-10,atol=1e-12)
    assert cov["exact_fcp_matches"]==165 and cov["fcp_matched_guild_n_nonmissing"]==110
    allq=x[x.pc.notna()].copy()
    assert set(allq.pc_morphology)=={"s","g"}
    # Origin authors treat guild breadth as one vs more than one. Zero
    # recorded groups is neither category; omit zero and unknown in joint.
    observed=allq.pc_guild_n.dropna()
    assert observed.between(0,8).all() and observed.mod(1).eq(0).all()
    allq[M]=allq.pc_morphology.eq("s").astype(float)
    allq[S]=np.where(allq.pc_guild_n.ge(1),allq.pc_guild_n.eq(1).astype(float),np.nan)
    q=allq[allq.env_n.ge(20)&allq.env_cells.ge(5)&allq.colour_valid_n.ge(20)].dropna(subset=BASE+list(OUTCOMES)).copy()
    assert len(q)==155
    # Reproduce the six parent effects before the extension; no new
    # outcome/guild screen used to choose the PC benchmark.
    reproduced=[]
    for i,y in enumerate(OUTCOMES):
        for ci,reg in enumerate(REGIMES):
            base=[v for v in BASE if reg==REGIMES[1] or v!="colour_valid_n"]
            orig=parent_fit(q,y,base,False,SEED+10*i+ci)
            prev=old["tests"][y][reg]
            assert orig["status"]==prev["status"]=="estimable" and orig["support"]==prev["support"]
            assert abs(orig["effects"]["pc_difference_per_unit"]["coefficient"]-prev["effects"]["pc_difference_per_unit"]["coefficient"])<1e-10
            reproduced.append([y,reg])
    panels={}
    for pi,(panel,cols) in enumerate(TARGETS.items()):
        p=q.dropna(subset=cols).copy()
        # Same prior definition of families informative for PC. Compare
        # all joint exposures on that single panel.
        p=p.loc[p.groupby("pc_family").pc.transform(lambda z:z.max()-z.min()).gt(1e-8)].copy()
        ss=support(p,cols)
        covars={c:float(p[c].mean()) if len(p) else None for c in cols}
        correlation=p[cols].corr().to_numpy()
        assert np.isfinite(correlation).all()
        tests={}
        for i,y in enumerate(OUTCOMES):
            tests[y]={}
            for ci,reg in enumerate(REGIMES):
                base=[v for v in BASE if reg==REGIMES[1] or v!="colour_valid_n"]
                tests[y][reg]=fit(p,cols,y,base,SEED+1000+100*pi+10*i+ci)
                assert tests[y][reg]["support"]==ss
        panels[panel]={"support":ss,"exposure_order":cols,"exposure_means":covars,
                       "raw_exposure_correlation":correlation.tolist(),"tests":tests}
    # Missingness is not an estimate of true specialization.
    availability={}
    for k,g in allq.assign(guild_status=np.select([allq.pc_guild_n.eq(0),allq.pc_guild_n.ge(1)],["zero_recorded","positive_recorded"],default="missing_or_variable")).groupby("guild_status"):
        availability[k]={"n":len(g),"pc_mean":float(g.pc.mean()),"morphology_counts":g.pc_morphology.value_counts().to_dict()}
    result={"stage":"Exploratory separation of three pollination descriptors",
      "parent_run":47303496186,"parent_zip_sha256":PRIOR_ZIP,
      "source_coverage":cov,"reproduced_parent_coefficients":reproduced,
      "guild_availability_all165":availability,"primary_family":FAMILY,"panels":panels,
      "scope":"Joint models: PC per 0-to-1 unit, morphology specialized minus generalized, one known guild minus multiple known guilds. Same native-source species summaries and landscape quality filters as parent. Zero/unknown guilds excluded from joint three-exposure panel. Families must have PC variation; each target needs >=5 varying families; n>=50, >=20 genera, >=25 residual df, binary level >=10. Equal species, family intercepts, prior environment/coverage/cohort and growth form/life history covariates; 9999 genus wild-score HC2 draws; approximate family-of-30 intervals across both panels and both count regimes. Single-exposure coefficients and drop-one partial R2 are descriptive on the same support, not causality or held-out predictive ability. Leave-family-out ranges are descriptive sensitivity. Guild count available from GloPL records in source methods, not standardized sampling of realized networks; morphology combines multiple structural and reward traits. No imputation, new observer split, local selection inference, or spatial model after parent support failure. Neither model is prospective independent replication."}
    a.out.mkdir(parents=True,exist_ok=True)
    allq[["inat_taxon_id","species","pc_family","pc","pc_morphology","pc_guild_n",M,S]].to_csv(a.out/"joined165.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_POLLINATOR_STRATEGY_SEPARATION_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
def main():
    p=argparse.ArgumentParser()
    for k in ("intake","landscape","prior","out"):p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
if __name__=="__main__":main()
