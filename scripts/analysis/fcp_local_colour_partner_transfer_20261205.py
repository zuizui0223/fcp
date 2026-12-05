#!/usr/bin/env python3
"""Across-host regional partner prediction from frozen FCP photographic colour.
Not a within-species morph or causal selection test.
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_geographic_bee_partner_turnover_20261204 import download, read_bees, photos, FRACTIONS, sha
from fcp_beebdc_regional_colour_20261204 import fold_for
from fcp_xie_island_spectral_transfer_20261205 import fit, loss, pca_train, selftest
MIN_PHOTOS=3
MIN_HOSTS=3
MIN_BEE_GENERA=3
MIN_UNITS=20
MIN_TRAIN_EVENTS=10
MIN_CELLS=20
MIN_BLOCKS=10
MIN_FOLDS=4
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
CLIMATE_SHA="00513224583665ec0f2f955a4ec252730c4deb2004cce9e793492a3f26df4dcf"

def taxonomy_prior(train,pg,nb):
    ng=int(pg.max())+1
    observed=np.zeros((ng,nb));expected=np.zeros_like(observed)
    bee_events=np.zeros(nb)
    for t in train:
        y=t["y"];b=t["b"]
        e=np.outer(y.sum(1),y.sum(0))/y.sum()
        np.add.at(observed,(pg[t["p"]][:,None],b[None,:]),y)
        np.add.at(expected,(pg[t["p"]][:,None],b[None,:]),e)
        bee_events[b]+=y.sum(0)
    return np.log((observed+1)/(expected+1))[pg],bee_events

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","climate","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    selftest()
    assert sha(a.photos)==PHOTO_SHA and sha(a.climate)==CLIMATE_SHA
    names,panel,pcov=photos(a.photos,a.climate)
    assert len(names)==4475 and pcov["classified_photos"]==227107
    srcdir=a.out.parent/"source";srcdir.mkdir(exist_ok=True)
    path,source=download(srcdir)
    raw,bcov=read_bees(path,set(names.species))
    assert len(raw)==173449 and int(raw.explicit_inaturalist.sum())==94632
    # Provenance separation, not proof of independent records. Same fixed geographic grid.
    b=raw.loc[~raw.explicit_inaturalist].drop_duplicates(["species","bee","tx","ty","ix","iy"]).copy()
    b["bee_genus"]=b.bee.str.split().str[0]
    hosts=panel.loc[panel.photo_n.ge(MIN_PHOTOS)].copy()
    keys=["species","ix","iy"]
    h=hosts.merge(b.groupby(keys).size().rename("units").reset_index(),on=keys,how="inner",validate="one_to_one")
    h=h.sort_values(keys).reset_index(drop=True)
    h["pid"]=np.arange(len(h));h["plant_genus"]=h.species.str.split().str[0]
    j=b.merge(h[keys+["pid"]],on=keys,how="inner",validate="many_to_one")
    bg=sorted(j.bee_genus.unique());bidx={g:i for i,g in enumerate(bg)}
    j["bid"]=j.bee_genus.map(bidx).astype(int)
    features=h[["s_"+k for k in FRACTIONS]].to_numpy(float)
    pg=pd.Categorical(h.plant_genus).codes
    tables=[];coverage=[]
    for (ix,iy),g in j.groupby(["ix","iy"],sort=True):
        pp=np.sort(g.pid.unique());bb=np.sort(g.bid.unique())
        y=g.groupby(["pid","bid"]).size().unstack(fill_value=0).reindex(index=pp,columns=bb,fill_value=0).to_numpy(float)
        assert int(y.sum())==len(g) and np.all(y.sum(0)>0) and np.all(y.sum(1)>0)
        bx=int(ix)//5;by=int(iy)//5;fold=fold_for(bx,by)
        ok=len(pp)>=MIN_HOSTS and len(bb)>=MIN_BEE_GENERA and len(g)>=MIN_UNITS
        rec={"ix":int(ix),"iy":int(iy),"block_x":bx,"block_y":by,"fold":fold,"hosts":len(pp),
             "bee_genera":len(bb),"units":len(g),"eligible":ok}
        coverage.append(rec)
        if ok:tables.append(dict(rec,p=pp,b=bb,y=y))
    cv=pd.DataFrame(coverage)
    candidates=len(tables);blocks=len({(t["block_x"],t["block_y"]) for t in tables})
    fold_n=[sum(t["fold"]==i for t in tables) for i in range(5)]
    # Support only; no searching alternate thresholds. Distinct cross-host endpoint.
    ok=candidates>=MIN_CELLS and blocks>=MIN_BLOCKS and sum(n>=3 for n in fold_n)>=MIN_FOLDS
    support={"source_non_inat_host_bee_units":len(b),"matched_host_cells":len(h),
        "matched_hosts":int(h.species.nunique()),"matched_cells":len(coverage),
        "eligible_cells":candidates,"eligible_blocks":blocks,"eligible_fold_cells":fold_n,
        "eligible_hosts":int(h.iloc[np.unique(np.concatenate([t["p"] for t in tables]))].species.nunique()) if tables else 0}
    print("FCP_LOCAL_COLOUR_PARTNER_SUPPORT",json.dumps(support),flush=True)
    rows=[]
    if ok:
        for f in range(5):
            train=[t for t in tables if t["fold"]!=f];test=[t for t in tables if t["fold"]==f]
            if not test:continue
            assert not ({(t["block_x"],t["block_y"]) for t in train}&{(t["block_x"],t["block_y"]) for t in test})
            ids=np.unique(np.concatenate([t["p"] for t in train]))
            assert len(ids)>=3
            pc=pca_train(features,ids)
            offset,events=taxonomy_prior(train,pg,len(bg));active=events>=MIN_TRAIN_EVENTS
            zero=np.zeros_like(offset)
            beta,nit=fit(train,pc,zero,len(bg),active)
            gamma,nit2=fit(train,pc,offset,len(bg),active)
            seen=set(h.iloc[ids].plant_genus)
            for t in test:
                p,bid,y=t["p"],t["b"],t["y"]
                prior=offset[np.ix_(p,bid)];x=pc[p]
                m0=loss(y,zero[np.ix_(p,bid)])
                m1=loss(y,x@beta[bid].T)
                m2=loss(y,prior)
                m3=loss(y,prior+x@gamma[bid].T)
                rows.append({k:t[k] for k in ("ix","iy","block_x","block_y","fold","hosts","bee_genera","units")}|{
                    "training_cells":len(train),"active_bee_genera":int(active.sum()),
                    "unseen_plant_genera":int(h.iloc[p].loc[~h.iloc[p].plant_genus.isin(seen),"plant_genus"].nunique()),
                    "inactive_bee_unit_fraction":float(y[:,~active[bid]].sum()/y.sum()),
                    "margin_only":m0,"colour":m1,"plant_genus":m2,"genus_plus_colour":m3,
                    "colour_gain":m0-m1,"increment_over_genus":m2-m3,
                    "iterations_colour":nit,"iterations_genus_colour":nit2})
    r=pd.DataFrame(rows)
    effects=None
    if ok:
        assert len(r)==candidates and not r.duplicated(["ix","iy"]).any()
        cols=["margin_only","colour","plant_genus","genus_plus_colour","colour_gain","increment_over_genus"]
        # Give 500 km blocks equal weight; cells within block equal weight.
        byblock=r.groupby(["block_x","block_y"],sort=True)[cols].mean()
        effects={"equal_block_mean":{k:float(byblock[k].mean()) for k in cols},
                 "equal_cell_mean":{k:float(r[k].mean()) for k in cols},
                 "positive_blocks":{k:int((byblock[k]>0).sum()) for k in cols[-2:]},
                 "folds":[{"fold":int(f),"cells":len(g),"blocks":int(g[["block_x","block_y"]].drop_duplicates().shape[0]),
                    "colour_gain":float(g.groupby(["block_x","block_y"]).colour_gain.mean().mean()),
                    "increment_over_genus":float(g.groupby(["block_x","block_y"]).increment_over_genus.mean().mean())}
                    for f,g in r.groupby("fold",sort=True)]}
    ledger=names.copy()
    ledger["matched_cells"]=ledger.species.map(h.groupby("species").size()).fillna(0).astype(int)
    if tables:
        elig=h.iloc[np.unique(np.concatenate([t["p"] for t in tables]))]
        ledger["eligible_cells"]=ledger.species.map(elig.groupby("species").size()).fillna(0).astype(int)
    else:ledger["eligible_cells"]=0
    ledger.to_csv(a.out/"species_coverage_4475.csv",index=False)
    cv.to_csv(a.out/"cell_coverage.csv",index=False)
    r.to_csv(a.out/"heldout_cell_scores.csv",index=False)
    result={"stage":"Across-host regional photographic colour and documented bee-genus interaction allocation",
        "status":"estimable_exploratory" if ok else "insufficient_geographic_support",
        "photo_sha256":PHOTO_SHA,"climate_sha256":CLIMATE_SHA,"interaction_source":source,
        "photo_coverage":pcov,"interaction_coverage":bcov,"support":support,"effects":effects,
        "scope":"Distinct across-species host comparison, not within-species colour geography. Fixed 100 km cells and 500 km five-fold block holdout. Local FCP cell mean square-root palette from >=3 classified photographs, exact-host GloBI explicitly floral records with no explicit iNaturalist provenance, bee-species × 10 km × host incidences. At least 3 hosts, 3 bee genera and 20 units per cell; >=20 cells, >=10 blocks and >=4 folds with >=3 cells. Observed held-out plant and bee incidence margins supplied; conditional allocation, not visit forecasting or resource availability. Training-only 3-PC colour representation, ridge bee-genus slopes, shrinkage plant-genus prior. Blocks equally weighted, no p values or causal claim. Noncontemporaneous, geographic and documentation biases, common provenance may remain. Does not test genetic morphs, preference or fitness."}
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_LOCAL_COLOUR_PARTNER_TRANSFER_COMPLETE",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
