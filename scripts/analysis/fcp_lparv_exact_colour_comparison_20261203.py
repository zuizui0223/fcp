#!/usr/bin/env python3
"""Compare human-scored corolla lobes with the original FCP photo assay.

Use the exact source-authenticated focal projection and minimal join extract
from the user-supplied Dryad archive. No new measurements or imputation.
The primary panel requires both observation and original photo ID equality.
An optional original ZIP permits direct reconstruction of the join extract.
"""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

PROJECTION_SHA="5021ee1a0ec7583c1f9e485edbe198b9e00afc1b24fe75faa2a5da22ddc16856"
JOIN_SHA="cbadf76bde2699dd06573fff120c0e3e937c94c0df8a275d84597a65df9c966a"
SOURCE_ZIP_SHA="59986a546c13ea89a48f1d963cbbd188f7fa8b62d42c8dd4cbe98e920f5ef7ea"
REFERENCE_SHA="feaebe6dbd5412230b94fd0322fa3d654335f855d7df2ae89f00846d7a7e2676"
README_SHA="1b11d9a476a57b487022ee7c75c857d24030b63fe087f76e32b20093d9c4a657"
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
HUES=("white","yellow","orange","red","pink","magenta","purple","blue","bronze")
FRACS=["flower_fraction_"+h for h in HUES]
LOBES=("white","pink","yellow")
FCP=("white","red_pink","yellow_orange","blue_purple","unclassified")
MAP={"white":"white","pink":"red_pink","yellow":"yellow_orange"}

def sha(b):return hashlib.sha256(b).hexdigest()

def reconstruct(q,path):
    assert sha(path.read_bytes())==SOURCE_ZIP_SHA
    with zipfile.ZipFile(path) as z:
        b=z.read("Data_Lparv_photopoints.csv")
        assert sha(b)==REFERENCE_SHA and sha(z.read("README.md"))==README_SHA
    r=pd.read_csv(io.BytesIO(b))
    r["reference_photo_id"]=r.image_url.str.extract(r"/photos/(\d+)/")[0].astype("int64")
    r["reference_date"]=pd.to_datetime(r.observed_on,format="%m/%d/%y").dt.strftime("%Y-%m-%d")
    assert len(r)==1071 and r.id.is_unique and r.reference_photo_id.is_unique
    assert r.flower_color_raw.value_counts().to_dict()=={"white":808,"pink":240,"yellow":23}
    j=q[["observation_id","photo_id"]].rename(columns={"photo_id":"fcp_photo_id"}).merge(
        r[["id","reference_photo_id","reference_date","flower_color_raw","throat"]],
        left_on="observation_id",right_on="id",how="left",validate="one_to_one").drop(columns="id")
    j["reference_photo_id"]=j.reference_photo_id.astype("Int64")
    j["exact_photo_match"]=j.reference_photo_id.eq(j.fcp_photo_id).fillna(False)
    csv=j.to_csv(index=False,lineterminator="\n",na_rep="")
    assert sha(csv.encode())==JOIN_SHA
    return True

def stats(a):
    a=np.asarray(a,float);a=a[np.isfinite(a)]
    return {"n":len(a),"mean":float(a.mean()) if len(a) else None,
            "median":float(np.median(a)) if len(a) else None,
            "min":float(a.min()) if len(a) else None,"max":float(a.max()) if len(a) else None}

def summarize(g):
    assert g.flower_color_raw.isin(LOBES).all()
    c=g[g.classified]
    mat={l:{k:int(((g.flower_color_raw==l)&(g.output_label==k)).sum()) for k in FCP} for l in LOBES}
    expected=c.flower_color_raw.map(MAP)
    # Coarse label compatibility is operational: the author's pink does
    # not prove equivalence to any instrumentally defined red/pink class.
    out={"n":len(g),"classified":len(c),"unclassified":len(g)-len(c),
         "date_agreement_n":int(g.date_agrees.sum()),"confusion_including_failures":mat,
         "coarse_agreement_among_classified":int(c.morph.eq(expected).sum()),
         "white_vs_rest_agreement_among_classified":int(c.morph.eq("white").eq(c.flower_color_raw.eq("white")).sum()),
         "reference_white_classified_nonwhite":int((c.flower_color_raw.eq("white")&~c.morph.eq("white")).sum()),
         "reference_nonwhite_classified_white":int((~c.flower_color_raw.eq("white")&c.morph.eq("white")).sum()),
         "reference_throat_counts":{str(k):int(v) for k,v in g.throat.fillna("unknown").value_counts().items()},
         "unclassified_failure_reasons":{str(k):int(v) for k,v in g.loc[~g.classified,"failure_reasons"].fillna("<missing>").value_counts().items()},
         "by_reference_lobe":{}}
    for l in LOBES:
        q=g[g.flower_color_raw.eq(l)];z=q[q.classified]
        out["by_reference_lobe"][l]={"n":len(q),"classified":len(z),
                "coarse_agreement":int(z.morph.eq(MAP[l]).sum()),
                "palette_white":stats(z.palette_white),
                "palette_yellow_orange":stats(z.palette_yellow_orange),
                "palette_red_pink":stats(z.palette_red_pink)}
    assert sum(sum(v.values()) for v in mat.values())==len(g)
    return out

def main():
    p=argparse.ArgumentParser()
    for k in ("projection","join","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--reference-zip",type=Path)
    a=p.parse_args()
    assert sha(a.projection.read_bytes())==PROJECTION_SHA
    assert sha(a.join.read_bytes())==JOIN_SHA
    q=pd.read_csv(a.projection)
    assert len(q)==100 and q.photo_id.is_unique and q.observation_id.is_unique
    assert q.species.eq("Leptosiphon parviflorus").all() and q.inat_taxon_id.eq(58965).all()
    q["classified"]=q.global_classifiable.astype(str).str.lower().isin(("true","1","yes"))
    assert q.classified.sum()==80 and q.loc[q.classified,"morph"].eq("white").sum()==62
    if a.reference_zip:reconstruct(q,a.reference_zip)
    r=pd.read_csv(a.join,dtype={"reference_photo_id":"Int64"})
    assert len(r)==100 and r.observation_id.is_unique and r.fcp_photo_id.is_unique
    assert q[["observation_id","photo_id"]].to_numpy().tolist()==r[["observation_id","fcp_photo_id"]].to_numpy().tolist()
    assert r.reference_photo_id.notna().sum()==29 and r.exact_photo_match.sum()==24
    assert r.exact_photo_match.eq(r.reference_photo_id.eq(r.fcp_photo_id).fillna(False)).all()
    d=q.merge(r,left_on=["observation_id","photo_id"],right_on=["observation_id","fcp_photo_id"],validate="one_to_one")
    d["date_agrees"]=pd.to_datetime(d.observed_on,errors="coerce",utc=True,format="mixed").dt.strftime("%Y-%m-%d").eq(d.reference_date)
    d["output_label"]=np.where(d.classified,d.morph,"unclassified")
    d["palette_white"]=np.nan;d["palette_yellow_orange"]=np.nan;d["palette_red_pink"]=np.nan
    f=d.loc[d.classified,FRACS].to_numpy(float)
    assert np.isfinite(f).all() and (f>=0).all() and (f.sum(axis=1)>0).all()
    f/=f.sum(axis=1,keepdims=True)
    d.loc[d.classified,"palette_white"]=f[:,0]
    d.loc[d.classified,"palette_yellow_orange"]=f[:,1]+f[:,2]+f[:,8]
    d.loc[d.classified,"palette_red_pink"]=f[:,3]+f[:,4]+f[:,5]
    allmatch=d[d.reference_photo_id.notna()]
    exact=d[d.exact_photo_match]
    different=allmatch[~allmatch.exact_photo_match]
    assert len(exact)==24 and exact.flower_color_raw.value_counts().to_dict()=={"white":22,"pink":2}
    assert exact.throat.eq("light").all() and len(different)==5
    j={"source_photo_sha256":PHOTO_SHA,"user_zip_sha256":SOURCE_ZIP_SHA,"reference_csv_sha256":REFERENCE_SHA,
       "readme_sha256":README_SHA,"fcp_projection_sha256":PROJECTION_SHA,"reference_join_extract_sha256":JOIN_SHA,
       "full_source_reconstructed_in_this_run":bool(a.reference_zip),"reference_total":1071,"reference_photo_ids_unique":1071,
       "reference_lobe_counts":{"white":808,"pink":240,"yellow":23},
       "reference_lobe_throat_counts":{"white":{"light":769,"dark":19,"unknown":20},"pink":{"light":140,"dark":87,"unknown":13},"yellow":{"light":20,"dark":0,"unknown":3}},
       "fcp_original_species_photos":100,"fcp_original_species_classified":80,"fcp_original_species_white":62,
       "primary_exact_photo":summarize(exact),"same_observation_different_photo_descriptive":summarize(different),
       "all_observation_matches_descriptive":summarize(allmatch),
       "scope":"Single species and exact published photo IDs, with human-scored lobe colour. Reference labels are not calibrated spectra. All exact matched throats are light, only two pink reference records, no yellow. Current or original archived pixels not remeasured; identical photo ID not proof of byte-identical historical versions. Include original rejected records and report class compatibility separately from white/nonwhite. No global accuracy or causal correction, no dark-throat effect estimate, no significance claim or observer split. Optional original ZIP can reconstruct the exact minimal join; this run authenticates the local join extract and original projection."}
    a.out.mkdir(parents=True,exist_ok=True)
    keep=["observation_id","photo_id","reference_photo_id","exact_photo_match","reference_date","date_agrees","flower_color_raw","throat","classified","output_label","failure_reasons","palette_white","palette_yellow_orange","palette_red_pink"]
    d.loc[d.reference_photo_id.notna(),keep].to_csv(a.out/"matched_lparv_ledger.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_LPARV_EXACT_COMPARISON_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
