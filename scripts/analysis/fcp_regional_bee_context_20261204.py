#!/usr/bin/env python3
"""Exploratory other-host bee context, distinct from focal-host partner turnover."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_geographic_bee_partner_turnover_20261204 import (
    download, read_bees, photos, standardized, distance_km, PHOTO_LABELS, FRACTIONS, sha
)
SEED=202612041
MIN_PHOTOS=3
MIN_INCIDENCES=20
MIN_OTHER_HOSTS=3
MIN_CELLS=6
MIN_TAXA=20
MIN_GENERA=10
DRAWS=32
BOOT=4999

def regional_cells(panel, b):
    # Restrict to explicit floral records from other exact plant species.
    # Source mentions of iNaturalist are excluded; unmarked overlap can remain.
    q=b.loc[~b.explicit_inaturalist].drop_duplicates(["species","bee","tx","ty","ix","iy"]).copy()
    q["genus"]=q.bee.str.split().str[0]
    levels=sorted(q.genus.unique())
    idx={k:i for i,k in enumerate(levels)}
    q["bee_index"]=q.genus.map(idx).astype(int)
    by={(int(i),int(j)):g for (i,j),g in q.groupby(["ix","iy"],sort=True)}
    out=[]; rng=np.random.default_rng(SEED)
    photo_panel=panel.loc[panel.photo_n.ge(MIN_PHOTOS)].sort_values(["ix","iy","species"])
    for (i,j),g in photo_panel.groupby(["ix","iy"],sort=True):
        reg=by.get((int(i),int(j)))
        if reg is None: continue
        for row in g.itertuples(index=False):
            # Exclusion is before deduplication across hosts: a bee incidence
            # reported on a focal host and an other host can enter only via the latter.
            others=reg.loc[reg.species.ne(row.species)]
            n_hosts=others.species.nunique()
            if n_hosts<MIN_OTHER_HOSTS: continue
            u=others.drop_duplicates(["bee","tx","ty"]).sort_values(["bee","tx","ty"])
            if len(u)<MIN_INCIDENCES: continue
            z=u.bee_index.to_numpy()
            draws=np.stack([rng.choice(z,MIN_INCIDENCES,replace=False) for _ in range(DRAWS)])
            d=row._asdict();d.update(other_host_n=int(n_hosts),bee_incidence_n=len(u),bee_draws=draws)
            out.append(d)
    return pd.DataFrame(out,columns=list(panel.columns)+["other_host_n","bee_incidence_n","bee_draws"]),{
        "non_inat_explicit_floral_records":int((~b.explicit_inaturalist).sum()),
        "non_inat_host_finecell_incidence_units":len(q),
        "regional_cells":len(by),"bee_genera":len(levels),
        "photo_cells_ge3":len(photo_panel)
    }

def estimates(d):
    rows=[]
    for sp,g in d.groupby("species",sort=True):
        if len(g)<MIN_CELLS:continue
        g=g.sort_values(["ix","iy"]).reset_index(drop=True)
        u,v=np.triu_indices(len(g),1)
        zz=np.stack(g.bee_draws.to_numpy())
        lev=np.unique(zz)
        local=np.searchsorted(lev,zz)
        a=np.zeros((DRAWS,len(g),len(lev)))
        for k in range(len(g)):
            for t in range(DRAWS):
                a[t,k]=np.bincount(local[k,t],minlength=len(lev))/MIN_INCIDENCES
        bee=(1-(np.sqrt(a[:,u])*np.sqrt(a[:,v])).sum(-1)).mean(0)
        c=g[["c_"+k for k in PHOTO_LABELS]].to_numpy(float)
        h=g[["s_"+k for k in FRACTIONS]].to_numpy(float)
        # Pure between-cell centroid contrast, subtracting the within-cell
        # contribution implicit in the parent cross-cell expected mismatch.
        cat=.5*((c[u]-c[v])**2).sum(1)
        cont=.5*((h[u]-h[v])**2).sum(1)
        dist=distance_km(g.latitude.to_numpy(),g.longitude.to_numpy(),u,v)
        temp=standardized(g[["BIO1","BIO5","BIO4"]].to_numpy(float))
        moist=standardized(g[["logBIO12","logBIO14","BIO15"]].to_numpy(float))
        td=np.sqrt(((temp[u]-temp[v])**2).mean(1))
        md=np.sqrt(((moist[u]-moist[v])**2).mean(1))
        e=np.log1p(g.bee_incidence_n.to_numpy(float));p=np.log1p(g.photo_n.to_numpy(float))
        hs=np.log1p(g.other_host_n.to_numpy(float))
        z=np.column_stack([np.ones(len(u)),np.log1p(dist),td,md,
            (e[u]+e[v])/2,np.abs(e[u]-e[v]),(p[u]+p[v])/2,(hs[u]+hs[v])/2])
        q,s,_=np.linalg.svd(z,full_matrices=False)
        rank=int((s>s[0]*max(z.shape)*np.finfo(float).eps*10).sum());q=q[:,:rank]
        x=bee-q@(q.T@bee)
        if len(x)-rank-1<7 or np.std(x)<.025:continue
        denom=float(x@x)
        row={"species":sp,"genus":sp.split()[0],"cells":len(g),"pairs":len(x),
             "predictor_residual_sd":float(np.std(x))}
        for key,y in [("categorical_centroid",cat),("continuous_centroid",cont)]:
            row[key]=float(x@(y-q@(q.T@y))/denom)
        rows.append(row)
    r=pd.DataFrame(rows,columns=["species","genus","cells","pairs","predictor_residual_sd","categorical_centroid","continuous_centroid"])
    ok=len(r)>=MIN_TAXA and r.genus.nunique()>=MIN_GENERA
    out={"status":"estimable_exploratory" if ok else "insufficient_multitaxon_support",
         "taxa":len(r),"genera":int(r.genus.nunique()),"cells":int(r.cells.sum()),
         "pairs_descriptive":int(r.pairs.sum()),"effects":{}}
    for key in ["categorical_centroid","continuous_centroid"]:
        v=r[key].to_numpy(float)
        e={"mean":float(v.mean()) if len(v) else None,"positive":int((v>0).sum()),
           "negative":int((v<0).sum()),"family2_interval":None}
        if ok:
            blocks=[g[key].to_numpy(float) for _,g in r.groupby("genus",sort=True)]
            rng=np.random.default_rng(SEED+10)
            draw=[np.concatenate([blocks[i] for i in rng.integers(len(blocks),size=len(blocks))]).mean() for _ in range(BOOT)]
            e["family2_interval"]=np.quantile(draw,[.0125,.9875]).tolist()
        out["effects"][key]=e
    return r,out

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","climate","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    scratch=a.out.parent/"source";scratch.mkdir(exist_ok=True)
    names,panel,pcov=photos(a.photos,a.climate)
    path,src=download(scratch)
    # This estimand uses all valid species-level source hosts, not only FCP taxa.
    all_hosts=pd.read_csv(path,usecols=["plant_species"],encoding="latin-1",low_memory=False).plant_species.dropna().astype(str).str.strip()
    all_hosts=set(all_hosts[all_hosts.str.fullmatch(r"[A-Z][A-Za-z.-]+ [a-z][A-Za-z.-]+")])
    b,bcov=read_bees(path,all_hosts)
    d,regional=regional_cells(panel,b)
    r,primary=estimates(d)
    cover=names.copy()
    for k,x in [("photo_cells",panel),("eligible_regional_cells",d)]:
        cover[k]=cover.species.map(x.groupby("species").size()).fillna(0).astype(int)
    assert len(cover)==4475 and cover.inat_taxon_id.is_unique
    support={"eligible_cells":len(d),"eligible_taxa":int(d.species.nunique()),
             "taxa_ge6_eligible_cells":int(cover.eligible_regional_cells.ge(MIN_CELLS).sum())}
    cover.to_csv(a.out/"species_coverage_4475.csv",index=False)
    r.to_csv(a.out/"species_contrasts.csv",index=False)
    d.drop(columns=["bee_draws"]).to_csv(a.out/"matched_regional_cells.csv",index=False)
    j={"stage":"Other-host regional documented bee context and pure photo-colour centroid turnover",
       "source":src,"photo_sha256":sha(a.photos),"climate_sha256":sha(a.climate),
       "photo_coverage":pcov,"interaction_coverage":bcov,"regional_coverage":regional,
       "matched_support":support,"primary":primary,
       "scope":"100 km equal-area cells. All exact species-level documented hosts. Exclude focal host and explicit iNaturalist provenance; unmarked shared provenance remains possible. At least 3 classified photos, 3 other plant host species, 20 deduplicated bee-species by 10 km incidence units. 32 draws of 20 incidences, bee-genus Hellinger squared. Pure photo-colour centroid contrasts, not random cross-cell expected mismatch. Adjust distance, thermal/moisture distance, bee effort mean/difference, photo effort and other-host richness. Fixed >=6 cells per plant, rank/residual support; >=20 taxa and >=10 genera for species-equal genus bootstrap family-of-two intervals. No focal host pollination, availability, abundance, fitness, causal selection, temporal alignment or independent image validation claim."}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_REGIONAL_BEE_CONTEXT_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
