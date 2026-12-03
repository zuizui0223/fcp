#!/usr/bin/env python3
"""Reanalyse Wenzell et al. 2025 paired-part spectra from four selected lines.

Plant averages, not wavelengths, flowers or technical scans, are the units.
The source Figshare files and publisher workbook are authenticated separately.
No incomplete-plant imputation; unavailable parts/contrasts are explicit.
"""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl

ZIP_SHA="7f96f5421f3cc5a0b2b516a8cd2a15096ed7cbc65b98f886ec6f389eb851a609"
BOOK_SHA="038d014ffc5c51365a5ff56240aad4948b135d1e2bdab7dd76d2a26f9a98a7bd"
FILE={
 "McY":("13770-refspec-averages.csv","25aebd75948d3378f440d8cb75789db78f1b749140a5a94b5c0d6b743639d9b2"),
 "McR":("CE10-refspec-averages.csv","f8218c3d8045a44b7a25da9f2faff7de6d501a4ea10bec24e3fc6c476f74cd2b"),
 "MvR":("MVBL-refspec-averages.csv","c0afb89989fe426ef1241f388c02ca51599a908915a85467cc6be374b77bb8b8"),
 "MvY":("MVYL-refspec-averages.csv","d7e9d822bbcd17c98290ee027b9aecc61aa198dde0c99864a9b3e506d0ecf2d1")}
PARTS=["centre_petal_lobe","lower_side_petal_lobe","upper_side_petal_lobe","throat"]
ALL=[f"ref_{i}" for i in range(300,701,10)]
VISIBLE=[f"ref_{i}" for i in range(400,701,10)]
BOOT=4999
SEED=20261204

def sha(b):return hashlib.sha256(b).hexdigest()
def member(z,n):
    k=[x for x in z.namelist() if Path(x).name==n]
    assert len(k)==1,(n,k)
    return z.read(k[0])
def matrix(g,parts):
    # Restrict to complete plants for each joint contrast; never join A/B
    # labels across lines as if they were the same individuals.
    counts=g.groupby("PlantAvg").Tissue.agg(set)
    ids=sorted(counts.index[counts.map(lambda x:set(parts)<=x)])
    if not ids:return np.empty((0,len(parts),len(VISIBLE))),[]
    q=g.set_index(["PlantAvg","Tissue"])
    a=np.stack([q.loc[[(i,p) for p in parts],VISIBLE].to_numpy(float) for i in ids])
    assert a.shape==(len(ids),len(parts),len(VISIBLE)) and np.isfinite(a).all()
    return a,ids
def rms(x):return np.sqrt(np.mean(x*x,axis=-1))
def estimates(red,yellow,parts):
    d=yellow.mean(0)-red.mean(0)
    val=rms(d)
    out={p:float(v) for p,v in zip(parts,val)}
    if all(p in parts for p in PARTS[:3]):
        out["mean_three_lobe_RMS"]=float(np.mean([out[p] for p in PARTS[:3]]))
    if set(parts)==set(PARTS):
        out["throat_minus_mean_lobe_RMS"]=out["throat"]-out["mean_three_lobe_RMS"]
    return out,d
def compare(red,yellow,parts,seed):
    a,ai=matrix(red,parts);b,bi=matrix(yellow,parts)
    out={"parts":parts,"red_complete_plants":len(ai),"yellow_complete_plants":len(bi)}
    if min(len(a),len(b))<2:
        out.update(status="insufficient_common_part_plant_support")
        return out
    e,d=estimates(a,b,parts);out.update(status="estimated",estimates=e,
       signed_mean_difference_by_part={p:[float(x) for x in v] for p,v in zip(parts,d)})
    rng=np.random.default_rng(seed);draw=[]
    for _ in range(BOOT):
        x=a[rng.integers(len(a),size=len(a))];y=b[rng.integers(len(b),size=len(b))]
        z,_=estimates(x,y,parts);draw.append([z[k] for k in e])
    bs=np.array(draw)
    out["plant_bootstrap_percentile95_descriptive"]={k:[float(x) for x in np.quantile(bs[:,i],[.025,.975])] for i,k in enumerate(e)}
    out["bootstrap_draws"]=BOOT
    out["scope"]="Plant resampling within the four selected lines, joint across parts; percentile intervals conditional on lines and observed plants, not independent evolutionary transitions or calibrated pollinator colour-space distances."
    return out

def read_pigments(w,sheet,expected):
    # Exact publisher figure tables: header row 3, 20 individual samples
    # (five plants for each of the four lines). Do not parse later panels
    # as pigments or pool chemical signals across different compounds.
    rows=list(w[sheet].iter_rows(min_row=3,max_row=23,max_col=2+len(expected),values_only=True))
    assert list(rows[0])==["PlantAvg","SampleType",*expected],(sheet,rows[0])
    d=pd.DataFrame(rows[1:],columns=rows[0])
    assert len(d)==20 and not d.duplicated(["SampleType","PlantAvg"]).any()
    assert d.SampleType.value_counts().to_dict()=={x:5 for x in FILE}
    q=d[expected].apply(pd.to_numeric,errors="raise")
    assert np.isfinite(q.to_numpy()).all() and (q.to_numpy()>=0).all()
    d[expected]=q
    out={}
    for sp in ("Mc","Mv"):
        a=d[d.SampleType==sp+"R"];b=d[d.SampleType==sp+"Y"]
        vals={}
        for k in expected:
            x=float(a[k].mean());y=float(b[k].mean())
            vals[k]={"red_mean_source_units":x,"yellow_mean_source_units":y,
                     "yellow_over_red":y/x if x>0 else None,
                     "red_detected_nonzero_n":int(a[k].gt(0).sum()),"yellow_detected_nonzero_n":int(b[k].gt(0).sum())}
        out[sp]=vals
    return {"n_samples":len(d),"n_per_line":5,"compound_contrasts":out,
            "scope":"Published per-compound values; ratios compare identical analyte within species; no total pigment from cross-compound sum, no LC-MS raw-data reprocessing, zeros preserved, no inference of tissue-specific chemistry."}

def main():
    p=argparse.ArgumentParser()
    for k in ("intake","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    assert sha(a.intake.read_bytes())==ZIP_SHA
    tables={}
    with zipfile.ZipFile(a.intake) as z:
        for line,(n,digest) in FILE.items():
            b=member(z,n);assert sha(b)==digest
            d=pd.read_csv(io.BytesIO(b))
            assert list(d.columns)==["PlantAvg","Tissue",*ALL]
            assert not d.duplicated(["PlantAvg","Tissue"]).any() and d.PlantAvg.notna().all()
            assert set(d.Tissue)<=set(PARTS)
            d[ALL]=d[ALL].apply(pd.to_numeric,errors="raise")
            assert np.isfinite(d[ALL].to_numpy()).all()
            tables[line]=d
        b=member(z,"41467_2025_57639_MOESM7_ESM.xlsx");assert sha(b)==BOOK_SHA
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    # Independent copy check against the exact Figure S2 publisher table.
    # Do not assume the publisher table has exactly the same number of
    # rows or starts/stops at the same location as the four Figshare files.
    rows=list(w["Figure S2"].iter_rows(min_row=3,max_row=500,max_col=44,values_only=True))
    assert list(rows[0])==["Line","PlantAvg","Tissue",*ALL]
    x=pd.DataFrame([r for r in rows[1:] if r[0] in FILE and r[2] in PARTS],columns=rows[0])
    assert not x.duplicated(["Line","PlantAvg","Tissue"]).any()
    y=pd.concat([d.assign(Line=k) for k,d in tables.items()],ignore_index=True)
    ix=["Line","PlantAvg","Tissue"]
    x=x.set_index(ix).sort_index();y=y.set_index(ix).sort_index()
    common=x.index.intersection(y.index)
    only_book=x.index.difference(y.index);only_csv=y.index.difference(x.index)
    crosscheck={"publisher_rows":len(x),"figshare_rows":len(y),"common_keys":len(common),
                "only_publisher_keys":[list(k) for k in only_book],
                "only_figshare_keys":[list(k) for k in only_csv]}
    print("FCP_WENZELL_SPECTRA_KEY_DIAGNOSTIC",json.dumps(crosscheck),flush=True)
    assert len(common)>0 and set(common.get_level_values("Line"))==set(FILE)
    differences=np.abs(x.loc[common,ALL].to_numpy(float)-y.loc[common,ALL].to_numpy(float))
    assert np.isfinite(differences).all()
    maxdiff=float(differences.max())
    crosscheck["max_absolute_difference_common"]=maxdiff
    crosscheck["common_values_match_1e_6"]=bool(maxdiff<1e-6)
    print("FCP_WENZELL_SPECTRA_COPY_DIAGNOSTIC",json.dumps(crosscheck),flush=True)
    assert maxdiff<1e-6,"common spectra differ beyond published rounding"
    # Figshare is the preselected primary data source; do not silently
    # substitute any workbook-only rows or discard unmatched CSV plants.
    support={k:{"rows":len(d),"plant_n":int(d.PlantAvg.nunique()),
                "parts_n":{p:int(d.loc[d.Tissue.eq(p),"PlantAvg"].nunique()) for p in PARTS},
                "spectral_value_range":[float(d[ALL].min().min()),float(d[ALL].max().max())]} for k,d in tables.items()}
    sp={}
    for i,(name,k) in enumerate([("Mimulus cardinalis","Mc"),("Mimulus verbenaceus","Mv")]):
        r=tables[k+"R"];s=tables[k+"Y"]
        sp[name]={"all_four_positions_primary":compare(r,s,PARTS,SEED+i),
                  "three_lobes_common_plant_panel":compare(r,s,PARTS[:3],SEED+10+i),
                  "individual_position_descriptive":{}}
        for j,part in enumerate(PARTS):
            sp[name]["individual_position_descriptive"][part]=compare(r,s,[part],SEED+20+4*i+j)
    anth=["Cyanidin-glucoside","Cyanidin-glucoside-rhamnoside","Pelargonidin-glucoside-rhamnoside",
          "Isomer-of-Pelargonidin-glucoside-rhamnoside","Pelargonidin-glucoside","Pelargonidin-pentoside",
          "Cyanidin-glucoside-acetate","Pelargonidin-glucoside-acetate"]
    caro=["Zeaxanthin","Antheraxanthin 1","Antheraxanthin 2","Violaxanthin","Neoxanthin","Mimulaxanthin"]
    anthocyanin=read_pigments(w,"Figure2",anth)
    carotenoid=read_pigments(w,"Figure3",caro)
    # Inspect structure of Figure 1 pigment-total panels and Figure 2C
    # gene-expression panel before making any numeric semantic assumptions.
    anchors={}
    for sheet in ("Figure1","Figure2"):
        q=[]
        for n,row in enumerate(w[sheet].iter_rows(min_row=1,max_row=160,max_col=12,values_only=True),1):
            if any(isinstance(x,str) and ("Data for" in x or "PlantAvg"==x or "SampleType"==x or "Gene" in x or "Absorbance" in x) for x in row):
                q.append({"row":n,"values":[str(v) if v is not None else "" for v in row]})
        anchors[sheet]=q
    w.close()
    result={"source_artifact_sha256":ZIP_SHA,"publisher_source_sha256":BOOK_SHA,
            "figshare_files":FILE,"publisher_figure_S2_max_absolute_difference":maxdiff,"publisher_crosscheck":crosscheck,
            "source_units":"Original author reflectance scale (0-100 scale; visible differences expressed in original reflectance units).",
            "wavelengths_nm":list(range(400,701,10)),"plant_support":support,
            "species":sp,"anthocyanin_compounds_figure2A":anthocyanin,"carotenoid_compounds_figure3A":carotenoid,
            "publisher_table_anchors_for_future_total_and_gene_comparison":anchors,
            "scope":"Two species, one selected red and one yellow line per species. Data are plant-averaged spectra; no pseudoreplication over wavelengths, flowers or scans. RMS between line mean spectra quantifies size of change, not a human or bee perceptual distance. Four-part complete plant comparison only where supported. Individual parts may differ in eligible plants and cannot substitute for a common-plant contrast. No geographic replication, no FCP classifier calibration, no metabolite cost, no causal selection, no taxon-wide evolutionary generalization."}
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_WENZELL_PART_COLOUR_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
