#!/usr/bin/env python3
"""Outcome-independent test of whether the specimen bee pool predicts recorded partners."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_geographic_bee_partner_turnover_20261204 import download,read_bees,sha
from fcp_beebdc_regional_colour_20261204 import fold_for

MIN_UNITS=5
MIN_TRAIN_CELLS=3
MIN_TAXA=20
MIN_GENERA=10
MIN_BLOCKS=10
MIN_FOLDS=4
HOST_SMOOTH=.05
REGION_SMOOTH=.10
UNKNOWN="__outside_BeeBDC_vocabulary__"
BEE_SHA="328a5116a6337d360af7f43cd482dca57220d83a0afdf6c8cc4609391d608b0b"
LEDGER_SHA="6d3c514b4080f60ae01c8c1282652814a28a2618c6d3e5a9cf857383be69ea74"

def probability(p,epsilon):
    p=np.asarray(p,float)
    assert p.ndim==1 and p.sum()>0 and np.all(p>=0)
    return (1-epsilon)*p/p.sum()+epsilon/len(p)

def predict(host_prior,reference_region,target_region):
    p=host_prior*target_region/reference_region
    assert np.isfinite(p).all() and np.all(p>0)
    return p/p.sum()

def selftest():
    p=probability([8,2,0],HOST_SMOOTH)
    r=probability([4,6,0],REGION_SMOOTH)
    assert np.allclose(predict(p,r,r),p)
    assert predict(p,r,probability([1,9,0],REGION_SMOOTH))[1]>p[1]

def main():
    p=argparse.ArgumentParser();p.add_argument("--coverage",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);selftest()
    srcdir=a.out.parent/"source";srcdir.mkdir(exist_ok=True)
    d=a.coverage
    receipt=json.loads((d/"results.json").read_text())
    assert receipt["status"]=="coverage_gate_pass_only" and receipt["source"]["observed_sha256"]==BEE_SHA
    assert sha(d/"bee_genus_incidence_by_cell.csv.gz")==LEDGER_SHA
    ledger=pd.read_csv(d/"bee_genus_incidence_by_cell.csv.gz")
    cells=pd.read_csv(d/"bee_cell_coverage.csv")
    names=pd.read_csv(d/"species_coverage_4475.csv")[["species","inat_taxon_id"]]
    assert len(names)==4475 and names.species.is_unique and names.inat_taxon_id.is_unique
    chk=ledger.groupby(["ix","iy"]).incidence_units.sum().rename("bee_units").reset_index()
    pd.testing.assert_frame_equal(chk,cells[["ix","iy","bee_units"]].sort_values(["ix","iy"]).reset_index(drop=True),check_dtype=False)
    assert ledger.incidence_units.sum()==421368 and ledger.bee_genus.nunique()==505
    eligible=cells.loc[cells.bee_units.ge(20)&cells.fine_cells.ge(3)].copy()
    assert len(eligible)==2050
    vocab=sorted(ledger.bee_genus.unique())+[UNKNOWN]
    assert len(vocab)==506
    l=ledger.merge(eligible[["ix","iy"]],on=["ix","iy"],how="inner",validate="many_to_one")
    mat=l.pivot(index=["ix","iy"],columns="bee_genus",values="incidence_units").reindex(columns=vocab).fillna(0)
    regions={key:probability(row,REGION_SMOOTH) for key,row in zip(mat.index,mat.to_numpy(float))}
    assert len(regions)==2050
    path,src=download(srcdir)
    b,bcov=read_bees(path,set(names.species))
    assert len(b)==173449 and int(b.explicit_inaturalist.sum())==94632
    # Explicit iNaturalist mention in GloBI provenance versus specimen-only BeeBDC.
    # This reduces obvious overlap but does not establish record independence.
    b=b.loc[b.explicit_inaturalist].drop_duplicates(["species","bee","tx","ty","ix","iy"]).copy()
    b["partner_genus"]=b.bee.str.split().str[0]
    b["outside_vocab"]=~b.partner_genus.isin(vocab)
    b.loc[b.outside_vocab,"partner_genus"]=UNKNOWN
    eligible_b=b.merge(eligible[["ix","iy"]],on=["ix","iy"],how="inner",validate="many_to_one")
    panels=eligible_b.groupby(["species","ix","iy"]).size().rename("partner_units").reset_index()
    panels=panels.loc[panels.partner_units.ge(MIN_UNITS)].copy()
    q=eligible_b.merge(panels[["species","ix","iy"]],on=["species","ix","iy"],how="inner",validate="many_to_one")
    profiles=q.groupby(["species","ix","iy","partner_genus"]).size().rename("units").reset_index()
    pm=profiles.pivot(index=["species","ix","iy"],columns="partner_genus",values="units").reindex(columns=vocab).fillna(0)
    assert len(pm)==len(panels) and int(pm.to_numpy().sum())==len(q)
    panels["block_x"]=panels.ix//5;panels["block_y"]=panels.iy//5
    panels["fold"]=[fold_for(i,j) for i,j in zip(panels.block_x,panels.block_y)]
    assert panels.groupby(["ix","iy"]).fold.nunique().max()==1
    assert panels.groupby(["block_x","block_y"]).fold.nunique().max()==1
    profiles={key:row/row.sum() for key,row in zip(pm.index,pm.to_numpy(float))}
    groups=[(sp,g.reset_index(drop=True)) for sp,g in panels.groupby("species",sort=True)]
    rows=[];folds=[]
    for fold in range(5):
        rf=[]
        for sp,g in groups:
            tr=g.loc[g.fold.ne(fold)];te=g.loc[g.fold.eq(fold)]
            if len(tr)<MIN_TRAIN_CELLS or not len(te):continue
            train_keys=[(int(i),int(j)) for i,j in zip(tr.ix,tr.iy)]
            host_prior=probability(np.mean([profiles[(sp,i,j)] for i,j in train_keys],axis=0),HOST_SMOOTH)
            reference=np.mean([regions[k] for k in train_keys],axis=0)
            for row in te.itertuples():
                key=(int(row.ix),int(row.iy))
                obs=profiles[(sp,*key)]
                aug=predict(host_prior,reference,regions[key])
                r={"species":sp,"plant_genus":sp.split()[0],"ix":key[0],"iy":key[1],
                   "block_x":int(row.block_x),"block_y":int(row.block_y),"fold":fold,
                   "train_cells":len(tr),"partner_units":int(row.partner_units),
                   "baseline_logloss":float(-obs@np.log(host_prior)),
                   "augmented_logloss":float(-obs@np.log(aug)),
                   "outside_vocab_fraction":float(obs[-1])}
                rf.append(r);rows.append(r)
        fr=pd.DataFrame(rf)
        if len(fr):
            fr["gain"]=fr.baseline_logloss-fr.augmented_logloss
            gain=float(fr.groupby("species").gain.mean().mean())
            n=fr.species.nunique()
        else:gain=None;n=0
        folds.append({"fold":fold,"test_taxa":int(n),"test_cells":len(fr),"gain_nats":gain})
    r=pd.DataFrame(rows,columns=["species","plant_genus","ix","iy","block_x","block_y","fold","train_cells","partner_units","baseline_logloss","augmented_logloss","outside_vocab_fraction"])
    taxa=int(r.species.nunique());genera=int(r.plant_genus.nunique());blocks=len(r[["block_x","block_y"]].drop_duplicates())
    nf=sum(x["test_taxa"]>=5 for x in folds)
    ok=taxa>=MIN_TAXA and genera>=MIN_GENERA and blocks>=MIN_BLOCKS and nf>=MIN_FOLDS
    if len(r):
        per=r.groupby("species")[["baseline_logloss","augmented_logloss","outside_vocab_fraction"]].mean()
        base=float(per.baseline_logloss.mean());aug=float(per.augmented_logloss.mean());outv=float(per.outside_vocab_fraction.mean())
        assert not r.duplicated(["species","ix","iy"]).any()
    else:base=aug=outv=None
    result={"stage":"Outcome-independent geographic transfer of documented bee-partner genus composition",
        "bee_source_sha256":BEE_SHA,"genus_ledger_sha256":LEDGER_SHA,"interaction_source":src,
        "interaction_coverage":bcov,"support":{"inat_partner_incidence_units":len(b),
         "matched_inat_partner_incidence_units":len(eligible_b),"eligible_host_cells":len(panels),
         "eligible_host_taxa":int(panels.species.nunique()),"evaluated_taxa":taxa,"evaluated_genera":genera,
         "evaluated_host_cells":len(r),"heldout_blocks":blocks,"folds_ge5_taxa":nf},
        "status":"transport_support_pass" if ok else "insufficient_transport_support",
        "species_equal_baseline_logloss":base,"species_equal_augmented_logloss":aug,
        "gain_nats":base-aug if base is not None else None,"relative_logloss_reduction":(base-aug)/base if base else None,
        "outside_vocab_fraction":outv,"folds_positive":sum(x["gain_nats"] is not None and x["gain_nats"]>0 for x in folds),
        "folds":folds,
        "scope":"No FCP colour data. Fixed 100 km cells; specimen BeeBDC genus incidence pool; explicitly iNaturalist-mention GloBI floral partner records thinned by host, bee species and 10 km cell. Unknown genus bucket, >=5 partner units per cell, >=3 training cells per host. Five frozen 500 km block folds. Baseline mean host training-cell frequency +5% uniform smoothing; augmented by ratio of test region composition (+10% uniform smoothing) to mean same-host training-region composition, normalized. Held-out logloss averaged by cell then species. No inferential p value; >=20 taxa, >=10 genera, >=10 blocks, >=4 folds with >=5 taxa. Shared sources, historical and reporting bias remain; recorded visits are not effective pollination or fitness. Proxy validation does not change the frozen colour null."}
    names["eligible_partner_cells"]=names.species.map(panels.groupby("species").size()).fillna(0).astype(int)
    names["evaluated"]=names.species.isin(r.species)
    names.to_csv(a.out/"species_coverage_4475.csv",index=False)
    panels.to_csv(a.out/"eligible_host_cells.csv",index=False)
    r.to_csv(a.out/"heldout_host_cell_scores.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_BEEBDC_PARTNER_PROXY_COMPLETE",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
