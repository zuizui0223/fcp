#!/usr/bin/env python3
"""Cross-project species-direct floral symmetry × frozen FCP landscape.

Wang 2023 source rows, island's pre-existing independent family gate.
No genus/family trait imputation. The strict panel additionally requires a
name/family-matched island checkpoint row and excludes known audited conflicts.
Family-fixed effects and genus-cluster uncertainty are not a full phylogeny.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp4475_growth_form_lifecycle_20261128 import load,wild_fit,BASE,THERMAL,FAMILY,BOOT

ISLAND_REF="6f895c783ee0986aefcfe4535445fbd5a4c4ef4c"
SNAP_SHA="3bd64313a940a436ff100cb4d721e5efae8b1838cb718f50fbb99a863aa0ca00"
GATE_SHA="9b009b8235a1bf59a258079c0a68b1b072ab23246e1b28168bf31db1195266d1"
CHECK_SHA="9834596fc2bd95d6075faa17a81d64fb3680fb148d02e2c71f58ea45cbb6336d"
AUDIT_SHA="ca5cb8c47878db3fa5b6764cae77ddc2879dbd108751c10ad304715dd9abe14a"
MAP={"RadSymmetry":"actinomorphic","BiSymmetry":"zygomorphic"}
EXCLUDE={"Apiaceae","Asteraceae","Brassicaceae","Cyperaceae","Poaceae"}
LEVELS=("zygomorphic","actinomorphic")
SEED=20261204

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p,h):
    assert sha(p)==h,(p,h)
    return pd.read_csv(p,dtype=str,keep_default_na=False)

def support(x):
    return {"species":len(x),"genera":int(x.genus.nunique()),
            "source_families":int(x.wang_family.nunique()),
            "counts":{k:int(x.symmetry.eq(k).sum()) for k in LEVELS},
            "mixed_families":int((x.groupby("wang_family").symmetry.nunique()==2).sum()),
            "mixed_genera":int((x.groupby("genus").symmetry.nunique()==2).sum())}

def build(a):
    d=load(a.landscape)
    assert len(d)==4475 and d.species.is_unique
    assert d.source_n.sum()==447500 and d.classifiable_n.sum()==227107
    s=read(a.snapshot,SNAP_SHA);g=read(a.gate,GATE_SHA)
    c=read(a.checkpoint,CHECK_SHA);v=read(a.audit,AUDIT_SHA)
    assert len(s)==279877 and s.source_row.is_unique
    assert len(c)==28083 and c.accepted_species.is_unique
    assert len(v)==1636 and v.accepted_species.is_unique
    g["approved"]=g.production_approved.str.lower().eq("true")
    assert g.approved.sum()==38
    good=set(g.loc[g.approved,"family"])
    assert not good&EXCLUDE
    assert int(v.accepted_correct.str.lower().eq("true").sum())==1601
    bad=set(v.loc[~v.accepted_correct.str.lower().eq("true"),"accepted_species"])
    assert len(bad)==35
    s=s.copy()
    s["symmetry"]=s.raw_symmetry.map(MAP)
    dup=s.accepted_species.duplicated(keep=False)
    s["source_status"]=np.select([
        dup,~s.accepted_species.str.fullmatch(r"[A-Z][A-Za-z.-]+ [a-z][A-Za-z.-]+"),
        s.symmetry.isna(),s.family.isin(EXCLUDE),s.accepted_species.isin(bad)],
        ["duplicate_source_species","not_exact_binomial","unsupported_state",
         "controversial_family","known_audit_conflict"],default="unique_noncontroversial")
    # Preserve all FCP taxa, including unmatched ones. Multiple source
    # rows for a name are rejected, not chosen by outcome or majority.
    rejected=s.loc[dup,"accepted_species"].unique()
    s1=s.loc[~dup,["accepted_species","family","genus","raw_symmetry","symmetry","source_status","source_row"]].rename(
       columns={"accepted_species":"species","family":"wang_family","genus":"wang_genus"})
    x=d.merge(s1,on="species",how="left",validate="one_to_one")
    assert len(x)==4475
    x.loc[x.species.isin(rejected),"source_status"]="duplicate_source_species"
    x["source_status"]=x.source_status.fillna("unmatched")
    eligible=x.source_status.eq("unique_noncontroversial")
    # Check checkpoint against its underlying source; no inferred traits.
    z=c.merge(s1,left_on="accepted_species",right_on="species",validate="one_to_one")
    assert len(z)==28083
    assert z.normalized_value.eq(z.symmetry).all()
    assert z.wang_family.isin(good).all()
    assert c.trait_name.eq("floral_symmetry").all()
    assert c.evidence_scope.eq("species_direct").all()
    assert c.name_match_method.eq("accepted_name_and_family_exact").all()
    x["checkpoint_candidate"]=x.species.isin(c.accepted_species)
    x["approved_family"]=x.wang_family.isin(good)
    x["strict"]=eligible&x.checkpoint_candidate&x.approved_family
    x["broad"]=eligible
    # Source's accepted-name genus must agree with the FCP name string;
    # genus is not used to supply a trait.
    assert x.loc[x.broad,"wang_genus"].eq(x.loc[x.broad,"species"].str.split().str[0]).all()
    assert x.loc[x.broad,"genus"].eq(x.loc[x.broad,"wang_genus"]).all()
    x["strategy"]=x.symmetry
    return x,{"source_rows":len(s),"approved_families":len(good),
              "checkpoint_rows":len(c),"audit_rows":len(v),"audit_agreements":1601,
              "known_conflicts_excluded_from_source":len(bad),
              "fcp_status_counts":x.source_status.value_counts().to_dict(),
              "fcp_checkpoint_candidate":int(x.checkpoint_candidate.sum()),
              "fcp_strict":support(x[x.strict]),"fcp_broad":support(x[x.broad])}

def family_design(x,interaction):
    # Retain only families in which both symmetry states occur, so
    # estimates do not depend on extrapolating pure-state families.
    z=x[x.groupby("wang_family").symmetry.transform("nunique").eq(2)].copy()
    F=pd.get_dummies(z.wang_family,prefix="family",drop_first=True,dtype=float)
    extra=[]
    for k in F:
        z[k]=F[k];extra.append(k)
        if interaction:
            n=k+"_x_thermal"
            z[n]=F[k]*z[THERMAL]
            extra.append(n)
    return z,extra

def fit(x,outcome,base,interaction,seed):
    z,fe=family_design(x,interaction)
    ss=support(z)
    if ss["mixed_families"]<5:
        return {"status":"insufficient_mixed_family_support","support":ss}
    res=wild_fit(z,LEVELS,outcome,base+fe,interaction,False,seed)
    res["support"]=ss
    # Same unadjusted family contrasts, descriptive and equal-family.
    means=z.groupby(["wang_family","symmetry"])[outcome].mean().unstack()
    if set(LEVELS)<=set(means.columns):
        res["raw_equal_mixed_family_difference"]=float((means[LEVELS[0]]-means[LEVELS[1]]).mean())
    return res

def analyze(x):
    d=x[x.env_n.ge(20)&x.env_cells.ge(5)&x.colour_valid_n.ge(20)].copy()
    sp=d[d.repeated5.eq(True)].dropna(subset=[
        f"{k}_{r}" for r in (50,250) for k in ("thermal_partition","moisture_partition","colour_partition")
    ]).copy()
    assert len(d)==4333 and len(sp)==1258
    out={}
    more=["env_near_fraction_250","colour_near_fraction_250",THERMAL,"moisture_partition_250"]
    # Use identical samples for the two measurement representations and
    # count-included/omitted regressions. Existing >=20 quality gate remains.
    for pi,panel in enumerate(("strict","broad")):
        aa=d[d[panel]].dropna(subset=BASE+["colour_D","hellinger_D"])
        bb=sp[sp[panel]].dropna(subset=BASE+more+["colour_D","hellinger_D","colour_partition_250","hellinger_partition_250"])
        tests={}
        for i,(key,q,base,interaction) in enumerate([
            ("colour_D",aa,BASE,False),("hellinger_D",aa,BASE,False),
            ("colour_partition_250",bb,BASE+more+["colour_D"],True),
            ("hellinger_partition_250",bb,BASE+more+["hellinger_D"],True)]):
            tests[key]={}
            for ci,regime in enumerate(("without_classifiable_count","with_classifiable_count")):
                b=[k for k in base if regime=="with_classifiable_count" or k!="colour_valid_n"]
                tests[key][regime]=fit(q,key,b,interaction,SEED+100*pi+10*i+ci)
        out[panel]={"common_diversity_support":support(aa),
                    "common_geography_support":support(bb),"tests":tests}
    return {"landscape_diversity_total":len(d),"landscape_geography_total":len(sp),"panels":out}

def main():
    p=argparse.ArgumentParser()
    for k in ("landscape","snapshot","gate","checkpoint","audit","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert FAMILY==12 and BOOT==9999
    x,provenance=build(a)
    j={"stage":"Exploratory cross-project floral symmetry macroecology",
       "island_source_commit":ISLAND_REF,"wang_source_doi":"10.1126/sciadv.adg2555",
       "source_hashes":{"snapshot":SNAP_SHA,"family_gate":GATE_SHA,"checkpoint":CHECK_SHA,"independent_audit":AUDIT_SHA},
       "primary_family":12,"bootstrap_draws":BOOT,"coverage":provenance,**analyze(x),
       "scope":"Strict primary: pre-existing island medium-quality checkpoint with exact species and island-family match, approved families and removal of independently documented conflicts; FCP joins exact name only (no separate FCP taxonomy verification). Broader secondary: unique explicit source species rows excluding controversial families and known conflicts, not equivalently validated. Source taxonomy used for family fixed effects. 4475 original FCP taxa and 447500 source photos unchanged. Compare bilateral minus radial within mixed families, with family-specific thermal slopes for spatial interaction, environmental/coverage/cohort adjustments, total variation control for spatial estimands. With/without classifiable-count sensitivity on identical support, both retain original quality gate. 12 approximate family-corrected fixed-design genus wild-score intervals per panel, not full phylogenetic adjustment or causal pollination/selection inference; fewer than 5 mixed families or helper support failure gives unestimable. No observer split, threshold tuning, or direct corolla shape, pollination or biological morph interpretation."}
    a.out.mkdir(parents=True,exist_ok=True)
    x[["inat_taxon_id","species","genus","wang_family","source_row","raw_symmetry","symmetry","source_status","checkpoint_candidate","approved_family","strict","broad"]].to_csv(a.out/"symmetry_join_4475.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_SYMMETRY_MACROECOLOGY_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
