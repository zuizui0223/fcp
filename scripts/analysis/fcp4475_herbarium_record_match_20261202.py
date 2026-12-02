#!/usr/bin/env python3
"""Compare original independent herbarium colour records with FCP photographs.

Primary matched comparison: same species and calendar month, <=100 km,
<=10 calendar years, climate-analog RMS <=0.5. Match without colour, one
record per side. No post hoc threshold changes. This compares observations
from different sampling frames, NOT paired specimens or classifier accuracy.
"""
import argparse, hashlib, json, zipfile, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from fcp_full4475_hypothesis_census_20261021 import (
    SOURCE_SHA,BIO_ARCHIVE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,
    load_original,all_coords_ok,sample_climate,
)

INTAKE_ZIP_SHA="a6a9691aed585e09566d36ab1e82652f73a660d0d5331aaeaf41affa6b184161"
WORKBOOK_SHA="5c14a22c4e653e559c12c72a2d91e1203d6625b91189e091eaaa9f6069f7374d"
R_SHA="133257f1edcb9c4d129c2e054e447ad115d1a72173995524560a61f7336c93c3"
WORKBOOK="Flower_Anthocyanin_Climate_Change_code_data.xlsx"
BIO=("BIO1","BIO5","BIO12","BIO14","BIO4","BIO15")
MEAN=np.array([12.577590749858636,27.245765121942785,6.700492877319493,
               3.1615314159296326,6.329412805127662,3.605520216313567])
SD=np.array([6.061166974482265,5.279546764748251,.5671753802676377,
             1.1851403193177763,.5358921052028819,.646884733460127])
RADIUS=100.
MAX_YEAR_GAP=10
ANALOG_RMS=.5
MIN_SUMMARY_PAIRS=5

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def load_herbarium(path,table):
    assert sha(path)==WORKBOOK_SHA
    h=pd.read_excel(path,sheet_name="full dataset",engine="openpyxl")
    assert len(h)==1944
    assert {"genus","species","ncm","lat.x","lon.x","year","month","color","colornum"}<=set(h)
    # The 12 source epithets are unique in this dataset. Verify genera too,
    # allowing only the two documented source-table spelling corrections
    # and the single pre-identified synonym.
    expected={x["published"].split()[-1]:x for x in table["species"]}
    assert len(expected)==12
    # Diagnose the original taxonomic storage before attempting a join.
    # Print only distinct taxonomic labels and counts, not specimens or locations.
    cols=[k for k in ("genus","species","sp","ncm","colornum") if k in h]
    audit=(h[cols].astype(str).groupby(cols,dropna=False).size()
           .rename("rows").reset_index().to_dict("records"))
    print("FCP_HERBARIUM_TAXONOMY_SCHEMA",json.dumps(audit,allow_nan=False),flush=True)
    # Accept an exact published epithet token in the species or sp column,
    # including a binomial, abbreviated binomial or trailing authority.
    # This does not fuzzy-match or infer identities from the colour outcome.
    def match_epithet(row):
        values=" ".join(str(row[k]).lower() for k in ("species","sp") if k in row)
        hits=[e for e in expected if re.search(r"(?<![a-z])"+re.escape(e)+r"(?![a-z])",values)]
        return hits[0] if len(hits)==1 else None
    h["epithet"]=h.apply(match_epithet,axis=1)
    h["source_genus"]=h.genus.astype(str).str.lower().str.strip()
    assert h.epithet.notna().all() and set(h.epithet)==set(expected), "Unknown or ambiguous original taxonomy; see FCP_HERBARIUM_TAXONOMY_SCHEMA"
    h["ncm"]=pd.to_numeric(h.ncm,errors="raise")
    assert h.ncm.isin([0,1]).all()
    h["white"]=(h.ncm==0).astype(float)  # published scoring: 0 unpigmented
    h["accepted"]=""
    h["tid"]=np.nan
    checks=[]
    for epithet,t in expected.items():
        m=h.epithet.eq(epithet)
        genera={t["published"].split()[0].lower(),t["accepted"].split()[0].lower()}
        q=h.loc[m]
        # The author's sp field explicitly assigns the two documented
        # exceptional rows to C.sepium and S.carolinense. Validate their
        # exact original spelling and counts, not outcome-driven identity.
        if epithet=="sepium":
            legacy=q.source_genus.eq("convolvulus")
            assert legacy.sum()==1 and q.loc[legacy,"species"].eq("sepium").all()
            genera.add("convolvulus")
        if epithet=="carolinense":
            typo=q.species.eq("caroliniense")
            assert typo.sum()==1 and q.loc[typo,"source_genus"].eq("solanum").all()
        expected_code=t["published"].split()[0][0]+"."+epithet
        assert q.sp.astype(str).str.strip().eq(expected_code).all(),(epithet,q.sp.unique().tolist())
        assert set(q.source_genus)<=genera,(epithet,q.source_genus.unique().tolist())
        assert len(q)==t["herbarium_total"],(epithet,len(q),t["herbarium_total"])
        assert int(q.white.sum())==t["herbarium_unpigmented"],(epithet,q.white.sum())
        col=pd.to_numeric(q.colornum,errors="raise")
        assert col.isin([0.,.5,1.]).all()
        assert int(col.eq(.5).sum())==t["herbarium_mixed"]
        assert int(col.eq(1.).sum())==t["herbarium_pigmented"]
        assert np.array_equal(col.gt(0).to_numpy(),q.ncm.eq(1).to_numpy())
        h.loc[m,"accepted"]=t["accepted"]
        if t["fcp_taxon_id"] is not None:h.loc[m,"tid"]=t["fcp_taxon_id"]
        checks.append({"species":t["accepted"],"rows":len(q),"unpigmented":int(q.white.sum()),
                       "pigmentation_recorded":int((1-q.white).sum())})
    h["latitude"]=pd.to_numeric(h["lat.x"],errors="coerce")
    h["longitude"]=pd.to_numeric(h["lon.x"],errors="coerce")
    for k in ("year","month"):h[k]=pd.to_numeric(h[k],errors="coerce")
    h["row_id"]=np.arange(len(h))
    metadata=pd.read_excel(path,sheet_name="metadata_full dataset",engine="openpyxl")
    meta={str(k):str(v) for k,v in metadata.iloc[:,:2].itertuples(index=False,name=None)}
    return h,checks,meta

def climate(g,archive):
    g=sample_climate(g.copy(),archive)
    v=g[list(BIO)].to_numpy(float)
    good=np.isfinite(v).all(axis=1)&(v[:,2:]>=0).all(axis=1)
    g=g.loc[good].copy();v=v[good];v[:,2:]=np.log1p(v[:,2:])
    z=(v-MEAN)/SD
    for j,k in enumerate(BIO):g["z"+k]=z[:,j]
    return g

def domains(g):
    z=g[["z"+k for k in BIO]].to_numpy(float)
    return np.column_stack([z[:,:2].mean(axis=1),z[:,2:4].mean(axis=1),z[:,4],z[:,5]])

def distances(a,b):
    l1=np.deg2rad(a.latitude.to_numpy(float))[:,None]
    l2=np.deg2rad(b.latitude.to_numpy(float))[None,:]
    o1=np.deg2rad(a.longitude.to_numpy(float))[:,None]
    o2=np.deg2rad(b.longitude.to_numpy(float))[None,:]
    z=np.sin((l1-l2)/2)**2+np.cos(l1)*np.cos(l2)*np.sin((o1-o2)/2)**2
    return 6371.0088*2*np.arcsin(np.sqrt(np.clip(z,0,1)))

def assign(mask,cost):
    # Each photo has a dummy unmatched option. Unmatched penalty larger
    # than the entire feasible cost budget guarantees maximum cardinality
    # before minimizing total geographic/time/climate mismatch.
    n,m=mask.shape
    if n==0 or m==0:return np.array([],int),np.array([],int)
    assert np.isfinite(cost).all() and (cost>=0).all()
    penalty=(n+1)*(float(cost.max())+1)
    C=np.column_stack([np.where(mask,cost,penalty*(n+2)),
                       np.full((n,n),penalty)])
    i,j=linear_sum_assignment(C)
    ok=j<m;i,j=i[ok],j[ok]
    assert mask[i,j].all() and len(np.unique(j))==len(j)
    return i,j

def describe(a,b,i,j,km,dy,cd):
    n=len(i)
    out={"pairs":n}
    if not n:return out
    p=a.iloc[i];h=b.iloc[j]
    wp=p.white.to_numpy(float);wh=h.white.to_numpy(float)
    col=pd.to_numeric(h.colornum,errors="raise").to_numpy(float)
    mixed=(col==.5)
    permissive=(col<1.).astype(float)
    assert np.array_equal(wh,(col==0.).astype(float))
    out.update(herbarium_mixed=int(mixed.sum()),herbarium_fully_pigmented=int((col==1.).sum()),
               herbarium_white_or_mixed=int(permissive.sum()),
               herbarium_white_or_mixed_fraction=float(permissive.mean()),
               photo_minus_white_or_mixed=float((wp-permissive).mean()),
               photo_white=int(wp.sum()),herbarium_white_only=int(wh.sum()),
               photo_white_fraction=float(wp.mean()),herbarium_white_fraction=float(wh.mean()),
               difference=float((wp-wh).mean()),photo_white_only_pair=int(((wp==1)&(wh==0)).sum()),
               herbarium_white_only_pair=int(((wp==0)&(wh==1)).sum()),
               both_white=int(((wp==1)&(wh==1)).sum()),both_nonwhite=int(((wp==0)&(wh==0)).sum()),
               mean_photo_white_palette=float(p.white_palette.mean()),
               mean_km=float(km[i,j].mean()),max_km=float(km[i,j].max()),
               mean_absolute_year_gap=float(dy[i,j].mean()),max_absolute_year_gap=int(dy[i,j].max()),
               mean_climate_rms=float(cd[i,j].mean()),max_climate_rms=float(cd[i,j].max()),
               photo_year_min=int(p.year.min()),photo_year_max=int(p.year.max()),
               herbarium_year_min=int(h.year.min()),herbarium_year_max=int(h.year.max()),
               photo_yellow_orange_count=int(p.morph.eq("yellow_orange").sum()))
    return out

def compare(a,b):
    out={"eligible_photo_n":len(a),"eligible_herbarium_n":len(b)}
    if len(a):out["eligible_photo_white_fraction"]=float(a.white.mean())
    if len(b):out["eligible_herbarium_white_fraction"]=float(b.white.mean())
    if not len(a) or not len(b):
        return dict(out,support={},primary={"pairs":0},historical_descriptive={"pairs":0})
    km=distances(a,b)
    dy=np.abs(a.year.to_numpy(float)[:,None]-b.year.to_numpy(float)[None,:])
    sm=a.month.to_numpy(int)[:,None]==b.month.to_numpy(int)[None,:]
    x,y=domains(a),domains(b)
    cd=np.sqrt(np.mean((x[:,None,:]-y[None,:,:])**2,axis=2))
    geo=km<=RADIUS;season=geo&sm;era=season&(dy<=MAX_YEAR_GAP)
    historical=season&(cd<=ANALOG_RMS)
    primary=era&(cd<=ANALOG_RMS)
    cost=km/RADIUS+dy/MAX_YEAR_GAP+cd/ANALOG_RMS
    masks={"geography":geo,"geography_month":season,"geography_month_decade":era,
           "geography_month_climate":historical,"primary_all_conditions":primary}
    out["support"]={k:{"candidate_pairs":int(v.sum()),"max_one_to_one_pairs":len(assign(v,cost)[0])} for k,v in masks.items()}
    for k,mask in (("primary",primary),("historical_descriptive",historical)):
        i,j=assign(mask,cost)
        out[k]=describe(a,b,i,j,km,dy,cd)
    return out

def summarize(rows,key):
    supported=[r[key] for r in rows if r[key]["pairs"]>0]
    adequate=[r for r in supported if r["pairs"]>=MIN_SUMMARY_PAIRS]
    out={"species_with_any_pairs":len(supported),"total_pairs":sum(r["pairs"] for r in supported),
         "species_with_at_least_five_pairs":len(adequate)}
    if supported:
        out["all_supported_species_equal_difference_descriptive"]=float(np.mean([r["difference"] for r in supported]))
    if adequate:
        out["five_pair_species_equal_difference_descriptive"]=float(np.mean([r["difference"] for r in adequate]))
        out["five_pair_species_equal_photo_white"]=float(np.mean([r["photo_white_fraction"] for r in adequate]))
        out["five_pair_species_equal_herbarium_white"]=float(np.mean([r["herbarium_white_fraction"] for r in adequate]))
    return out

def selftest():
    m=np.array([[True,True],[True,False]])
    c=np.array([[0.,1.],[1.,0.]])
    i,j=assign(m,c)
    assert len(i)==2 and list(j)==[1,0]
    i,j=assign(np.zeros((2,2),bool),c);assert len(i)==0
    print("FCP_HERBARIUM_MATCH_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","worldclim-bio","intake-zip","table-receipt","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert all([a.photos,a.worldclim_bio,a.intake_zip,a.table_receipt,a.out])
    assert sha(a.intake_zip)==INTAKE_ZIP_SHA
    a.out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(a.intake_zip) as z:
        b=z.read(WORKBOOK);r=z.read("Final_Herbarium_Code.R")
    assert hashlib.sha256(b).hexdigest()==WORKBOOK_SHA
    assert hashlib.sha256(r).hexdigest()==R_SHA
    workbook=a.out/WORKBOOK;workbook.write_bytes(b)
    table=json.loads(a.table_receipt.read_text())
    assert table["matched_species"]==8 and table["herbarium_records"]==1944
    h,checks,meta=load_herbarium(workbook,table)
    # No raw accession locations in result artifacts; input archive already
    # preserved. Retain only original public schema descriptions.
    workbook.unlink()
    raw,cl=load_original(a.photos)
    assert len(raw)==TOTAL_ROWS and len(cl)==CLASSIFIABLE_ROWS
    taxa={int(t["fcp_taxon_id"]):t for t in table["species"] if t["fcp_taxon_id"] is not None}
    cl=cl.loc[cl.inat_taxon_id.isin(taxa)].copy()
    assert len(cl)==441
    for tid,t in taxa.items():
        g=cl[cl.inat_taxon_id.eq(tid)]
        assert len(g)==t["fcp_classifiable_n"] and g.morph.eq("white").sum()==t["fcp_white"]
    cl=cl.loc[all_coords_ok(cl)&cl.date.notna().to_numpy()].copy()
    cl["year"]=cl.date.dt.year;cl["month"]=cl.date.dt.month
    cl=cl.loc[cl.year.between(2000,2025)].copy()
    # At most one classified photo per known iNaturalist observation,
    # chosen by photo ID without reference to colour. Missing IDs retained.
    cl=cl.sort_values("photo_id",kind="stable")
    dup=cl.observation_id.notna()&cl.duplicated(["inat_taxon_id","observation_id"])
    duplicate_photos=int(dup.sum());cl=cl.loc[~dup].copy()
    cl["white"]=cl.morph.eq("white").astype(float)
    cl["white_palette"]=cl.palette_norm9.map(lambda x:float(x[0]))
    h=h.loc[h.tid.notna()&h.latitude.between(-90,90)&h.longitude.between(-180,180)&
            h.year.between(1895,2019)&h.month.between(1,12)].copy()
    assert (h.year%1==0).all() and (h.month%1==0).all()
    cl=climate(cl,a.worldclim_bio);h=climate(h,a.worldclim_bio)
    rows=[]
    for tid,t in taxa.items():
        p=cl.loc[cl.inat_taxon_id.eq(tid)].reset_index(drop=True)
        q=h.loc[h.tid.eq(tid)].reset_index(drop=True)
        rows.append({"species":t["accepted"],"inat_taxon_id":tid,
                     "original_photo_n":t["fcp_classifiable_n"],"original_herbarium_n":t["herbarium_total"],
                     **compare(p,q)})
    j={"stage":"matched record-level descriptive comparator","source_photo_sha256":SOURCE_SHA,
       "source_bio_sha256":BIO_ARCHIVE_SHA,"workbook_sha256":WORKBOOK_SHA,"intake_zip_sha256":INTAKE_ZIP_SHA,
       "source_table_checks":checks,"source_metadata_relevant":{k:v for k,v in meta.items() if k in ("ncm","color","colornum","lat.x","lon.x","lat.y","lon.y","year","month")},
       "matched_species_register":8,"original_photo_n":441,"original_herbarium_n":1482,
       "duplicate_photo_observations_removed":duplicate_photos,
       "climate_date_complete_photo_n":len(cl),"climate_date_complete_herbarium_n":len(h),
       "matching":{"radius_km":RADIUS,"same_calendar_month":True,"max_year_gap":MAX_YEAR_GAP,
                   "analog_rms":ANALOG_RMS,"min_pairs_for_secondary_species_summary":MIN_SUMMARY_PAIRS},
       "scope":"Outcome-blind maximum-cardinality one-to-one matches among different source records. Primary includes all four fixed geographic, calendar month, date and climate restrictions. Historical descriptive omits decade restriction only. No p-values, no paired specimens, no measurement accuracy or biological frequency-change inference. Source definitions differ (herbarium white/cream-only accession vs photographic white class). Nonwhite photographs may include yellow/orange; count reported. Climate normals fixed to original photo archive scales. Herbarium coordinate uncertainty unavailable; matched observations need not be independent populations. No observer split.",
       "primary":summarize(rows,"primary"),"historical_descriptive":summarize(rows,"historical_descriptive"),"species":rows}
    # Exact reconstruction gate: preserve every existing matched summary.
    prior_path=Path(__file__).resolve().parents[2]/"results"/"fcp_sullivan_koski_record_match_verified_20261202.json"
    prior=json.loads(prior_path.read_text())
    assert prior["run_id"]==46821083835
    assert prior["primary"]==j["primary"] and prior["historical_descriptive"]==j["historical_descriptive"]
    before={q["inat_taxon_id"]:q for q in prior["species"]}
    for row in rows:
        old=before[row["inat_taxon_id"]]
        for k in ("primary","historical_descriptive"):
            q=row[k]
            for field,val in old[k].items():
                assert q[field]==val,(row["species"],k,field,q[field],val)
            if q["pairs"]:
                assert q["herbarium_white_only"]+q["herbarium_mixed"]+q["herbarium_fully_pigmented"]==q["pairs"]
                assert q["herbarium_white_or_mixed"]==q["herbarium_white_only"]+q["herbarium_mixed"]
    def mixed_panel(key):
        a=[r[key] for r in rows if r[key]["pairs"]]
        n=sum(q["pairs"] for q in a)
        return {"species":len(a),"pairs":n,
                "photo_white":sum(q["photo_white"] for q in a),
                "herbarium_white_only":sum(q["herbarium_white_only"] for q in a),
                "herbarium_mixed":sum(q["herbarium_mixed"] for q in a),
                "herbarium_fully_pigmented":sum(q["herbarium_fully_pigmented"] for q in a),
                "species_equal_photo_white":float(np.mean([q["photo_white_fraction"] for q in a])),
                "species_equal_herbarium_white_only":float(np.mean([q["herbarium_white_fraction"] for q in a])),
                "species_equal_herbarium_white_or_mixed":float(np.mean([q["herbarium_white_or_mixed_fraction"] for q in a])),
                "species_equal_difference_permissive":float(np.mean([q["photo_minus_white_or_mixed"] for q in a])),
                "species_positive":sum(q["photo_minus_white_or_mixed"]>1e-12 for q in a),
                "species_zero":sum(abs(q["photo_minus_white_or_mixed"])<=1e-12 for q in a),
                "species_negative":sum(q["photo_minus_white_or_mixed"]< -1e-12 for q in a)}
    j["posthoc_mixed_definition_sensitivity"]={
        "original_comparator_run":46821083835,"original_matched_summary_reconstructed":True,
        "scope":"Same matched summaries and deterministic matching as original run. Recode every mixed herbarium accession as white-present (permissive record indicator), not an estimate or bound on individual morph frequency. Post hoc descriptive sensitivity, no additional inference.",
        "primary":mixed_panel("primary"),"historical_descriptive":mixed_panel("historical_descriptive")}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_HERBARIUM_MATCH_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
