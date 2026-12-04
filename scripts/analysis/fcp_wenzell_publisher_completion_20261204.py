#!/usr/bin/env python3
"""Post hoc audit of publisher-only McR throat rows.

Keep the Figshare primary result unchanged. The five extra keys may represent missing placeholders;
verify measured wavelengths and never impute. Whole-corolla transcript
counts are summarized descriptively; they are not tissue-resolved expression.
"""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from fcp_wenzell_part_colour_mechanism_20261204 import (
    ZIP_SHA,BOOK_SHA,FILE,PARTS,ALL,compare,member,sha,SEED)

def main():
    p=argparse.ArgumentParser();p.add_argument("--intake",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    assert sha(a.intake.read_bytes())==ZIP_SHA
    csv=[]
    with zipfile.ZipFile(a.intake) as z:
        for line,(n,h) in FILE.items():
            b=member(z,n);assert sha(b)==h
            csv.append(pd.read_csv(io.BytesIO(b)).assign(Line=line))
        b=member(z,"41467_2025_57639_MOESM7_ESM.xlsx");assert sha(b)==BOOK_SHA
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    raw=list(w["Figure S2"].iter_rows(min_row=3,max_row=500,max_col=44,values_only=True))
    assert list(raw[0])==["Line","PlantAvg","Tissue",*ALL]
    x=pd.DataFrame([r for r in raw[1:] if r[0] in FILE and r[2] in PARTS],columns=raw[0])
    ix=["Line","PlantAvg","Tissue"]
    x=x.set_index(ix).sort_index();y=pd.concat(csv).set_index(ix).sort_index()
    assert len(x)==80 and len(y)==75 and x.index.is_unique and y.index.is_unique
    assert y.index.difference(x.index).empty
    extra=x.index.difference(y.index)
    assert set(extra)=={("McR",p,"throat") for p in "ABCDE"}
    dif=np.abs(x.loc[y.index,ALL].to_numpy(float)-y[ALL].to_numpy(float))
    assert np.isfinite(dif).all() and float(dif.max())<1e-6
    # Publisher-only keys need not contain actual observations. Audit
    # every cell, retaining literal NA/blank as missing, not as zero.
    ex=x.loc[extra,ALL]
    numeric=ex.replace("NA",np.nan).apply(pd.to_numeric,errors="raise")
    complete=np.isfinite(numeric.to_numpy(float)).all(axis=1)
    extra_audit=[{"key":list(k),"finite_wavelengths":int(np.isfinite(v).sum()),
                  "finite_visible_wavelengths":int(np.isfinite(v[10:]).sum()),
                  "missing_wavelengths_nm":[int(300+10*i) for i in np.flatnonzero(~np.isfinite(v))]}
                 for k,v in zip(extra,numeric.to_numpy(float))]
    print("FCP_WENZELL_PUBLISHER_ONLY_MISSINGNESS",json.dumps(extra_audit),flush=True)
    # Append only complete real spectra, not placeholder rows.
    completed=pd.concat([y,x.loc[extra[complete]]]).reset_index()
    assert len(completed)==75+int(complete.sum()) and not completed.duplicated(ix).any()
    assert np.isfinite(completed[ALL].to_numpy(float)).all()
    comp={}
    for i,(name,k) in enumerate([("Mimulus cardinalis","Mc"),("Mimulus verbenaceus","Mv")]):
        r=completed[completed.Line.eq(k+"R")];s=completed[completed.Line.eq(k+"Y")]
        q=compare(r,s,PARTS,SEED+i)
        comp[name]=q
    # Confirm earlier Mv primary all-four result and original Mc three-lobe
    # point estimates using the archived receipt, without changing them.
    prior=json.loads((Path(__file__).resolve().parents[2]/"results/fcp_wenzell_part_colour_mechanism_verified_20261204.json").read_text())
    assert prior["run_id"]==47207201361
    old=prior["species"]
    for name,q in comp.items():
        ref=old[name]["three_lobes_common_plant_panel"]["estimates"]
        lobe=compare(completed[completed.Line.eq(("Mc" if name=="Mimulus cardinalis" else "Mv")+"R")],completed[completed.Line.eq(("Mc" if name=="Mimulus cardinalis" else "Mv")+"Y")],PARTS[:3],SEED+10)
        for k,v in ref.items():assert abs(lobe["estimates"][k]-v)<1e-10
    assert comp["Mimulus verbenaceus"]==old["Mimulus verbenaceus"]["all_four_positions_primary"]
    # Whole-corolla original counts in Fig 2C. Verify column semantics
    # and report only exact original row labels and means within each line.
    rows=list(w["Figure2"].iter_rows(min_row=61,max_row=100,max_col=13,values_only=True))
    header=["Anthocyanin Regulator (Gene Count)",*[f"{line}_{i}" for line in ("MvY","MvR","McY","McR") for i in (1,2,3)]]
    assert list(rows[0])==header
    genes={}
    for r in rows[1:]:
        if r[0] is None or not isinstance(r[0],str) or not all(isinstance(v,(int,float)) for v in r[1:]):break
        assert r[0] not in genes
        g={k:np.array(r[1+3*i:4+3*i],float) for i,k in enumerate(("MvY","MvR","McY","McR"))}
        assert all(np.isfinite(v).all() and (v>=0).all() for v in g.values())
        genes[r[0]]={"line_means_original_counts":{k:float(v.mean()) for k,v in g.items()},
                      "line_nonzero_replicates":{k:int((v>0).sum()) for k,v in g.items()},
                      "yellow_over_red":{k:float(g[k+"Y"].mean()/g[k+"R"].mean()) if g[k+"R"].mean()>0 else None for k in ("Mc","Mv")}}
    # Document source total pigment header, without inventing a unit or
    # assuming that every panel is a standard rectangular table.
    pigment_rows=[]
    for i,r in enumerate(w["Figure1"].iter_rows(min_row=26,max_row=55,max_col=12,values_only=True),26):
        v=[str(x) if x is not None else "" for x in r]
        if any(v):pigment_rows.append({"row":i,"values":v})
    w.close()
    result={"source_intake_sha256":ZIP_SHA,"publisher_sha256":BOOK_SHA,
            "prior_run":47207201361,"publisher_only_keys":[list(k) for k in extra],"publisher_only_wavelength_audit":extra_audit,"publisher_only_complete_spectra":int(complete.sum()),
            "common_spectral_value_max_abs_difference":float(dif.max()),
            "prior_lobe_point_estimates_and_Mv_primary_reproduced":True,
            "completed_rows":len(completed),"plants_per_line":5,
            "publisher_completed_four_part_secondary":comp,
            "whole_corolla_anthocyanin_regulator_figure2C":genes,
            "whole_corolla_total_pigment_source_rows":pigment_rows,
            "scope":"Post hoc source-completion diagnostic: inspect five publisher-only McR throat keys for finite measured spectra. Append only complete numeric spectra, not missing placeholders. No imputation or changing primary estimates. Reproduce prior lobe points and Mv all-four result. One selected line per morph per species, plant bootstrap conditional on lines; not independent evolutionary transitions, geography, FCP calibration or perceptual distances. Gene counts are original whole-corolla source values, not normalized expression or an independent differential expression analysis; no spatial expression or biochemical costs inferred."}
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_WENZELL_PUBLISHER_COMPLETION_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
