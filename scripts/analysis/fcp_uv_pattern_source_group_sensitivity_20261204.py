#!/usr/bin/env python3
"""Source-coded continental group audit and complete source sensitivity.
Preserve the first run. Do not infer binomial identities from abbreviated codes.
Exclude the two discretely scored species in a separate sensitivity.
"""
import argparse,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_uv_pattern_geography_20261204 import (
    ZIP_SHA,BOOK_SHA,BOOK,sha,summarize_species,cluster_summary
)

def main():
    p=argparse.ArgumentParser()
    for k in ("intake","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.intake.read_bytes())==ZIP_SHA
    with zipfile.ZipFile(a.intake) as z:
        paths=[n for n in z.namelist() if Path(n).name==BOOK]
        assert len(paths)==1
        b=z.read(paths[0]);assert sha(b)==BOOK_SHA
    raw=pd.read_excel(io.BytesIO(b),sheet_name="Spatiotemp and Clim Mod Data",engine="openpyxl")
    raw.columns=raw.columns.str.strip()
    assert len(raw)==1238
    raw["genus"]=raw.Genus.astype(str).str.strip()
    raw["source_epithet"]=raw.Species.astype(str).str.strip()
    raw["source_group"]=raw.genus+" "+raw.source_epithet
    raw["continent"]=raw.Hemisphere.astype(str).str.strip().str.upper()
    for k in ("UVP","Latitude","Longitude","Year","MonthQuant"):raw[k]=pd.to_numeric(raw[k],errors="coerce")
    name=raw.Genus.notna()&raw.Species.notna()&raw.genus.ne("")&raw.source_epithet.ne("")
    numeric=(raw.UVP.between(0,1)&raw.Latitude.between(-90,90)&raw.Longitude.between(-180,180)&raw.Year.between(1941,2017)&raw.MonthQuant.between(1,12)&raw.Year.mod(1).eq(0)&raw.MonthQuant.mod(1).eq(0)&raw.PROJECT_ID.notna())
    duplicate=raw.PROJECT_ID.notna()&raw.PROJECT_ID.duplicated(keep=False)
    eligible=name&numeric&~duplicate&raw.continent.isin(["EA","AU","NAM"])
    assert set(raw.continent)=={"EA","AU","NAM"}
    assert raw.continent.value_counts().to_dict()=={"EA":643,"NAM":312,"AU":283}
    strict=name&raw.genus.str.fullmatch(r"[A-Z][a-zA-Z-]+")&raw.source_epithet.str.fullmatch(r"[a-z][a-z-]+")
    prior=raw.loc[strict&numeric&~duplicate]
    assert len(prior)==1172 and prior.source_group.nunique()==43
    audit=raw.assign(first_name_regex=strict,analysis_eligible=eligible).groupby(
        ["source_group","continent"],dropna=False).agg(raw_rows=("UVP","size"),
        first_name_regex=("first_name_regex","all"),eligible_rows=("analysis_eligible","sum")).reset_index()
    print("FCP_UVP_GROUP_CODE_AUDIT",audit.to_json(orient="records"),flush=True)
    d=raw.loc[eligible].copy()
    rows=[]
    for (group,continent),g in d.groupby(["source_group","continent"]):
        # Only source codes are interpreted here. Per the Methods, Mimulus
        # guttatus and both Utricularia vulgaris continental groups have
        # discrete rather than area-ratio UVP values.
        discrete=(group=="Mimulus guttatus" or g.genus.iloc[0]=="Utricularia")
        rows.append({"source_group":group,"continent":continent,"genus":g.genus.iloc[0],
                     "source_discrete_score":bool(discrete),**summarize_species(g)})
    q=pd.DataFrame(rows)
    def sums(f):
        out={}
        for key in ("matched_far_minus_near","unadjusted_far_minus_near"):
            s=cluster_summary(f,key)
            s["source_groups"]=s.pop("species")
            z=f[f[key].notna()]
            s["genus_equal_mean"]=float(z.groupby("genus")[key].mean().mean()) if len(z) else None
            if len(z) and z.genus.nunique()>1:
                s["leave_one_genus_out_mean_range"]=[float(v) for v in (
                    min(z[z.genus.ne(g)][key].mean() for g in z.genus.unique()),
                    max(z[z.genus.ne(g)][key].mean() for g in z.genus.unique()))]
            out[key]=s
        return out
    result={"source_zip_sha256":ZIP_SHA,"source_workbook_sha256":BOOK_SHA,
       "raw_records":len(raw),"eligible_records":len(d),"source_group_continent_n":len(q),
       "raw_group_continent_audit":json.loads(audit.to_json(orient="records")),
       "first_run_name_regex_removed_otherwise_eligible_rows":int((eligible&~strict).sum()),
       "first_run_reproduced_rows":len(prior),
       "all_source_group_continent":sums(q),
       "continuous_measurement_only":sums(q[~q.source_discrete_score]),
       "group_results":json.loads(q.to_json(orient="records")),
       "scope":"Post hoc source-code correction and scoring-method sensitivity. All nonempty source group strings retained and analyzed within source continent, not parsed as accepted binomials. Same fixed temporal and 50 km support rules as first run. Original study explicitly separates multiple continental distributions of the same species. Source groups not independent species; genus block uncertainty, genus-equal and leave-one-genus-out summaries address some dependence only. Exclude Mimulus guttatus and Utricularia source groups in continuous-only sensitivity because original Methods describes discrete UV scoring. No ozone attribution or cross-modal redefinition. No unverified synonym resolution."}
    a.out.mkdir(parents=True,exist_ok=True)
    q.to_csv(a.out/"source_group_continent_ledger.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_UVP_GROUP_SENSITIVITY_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
