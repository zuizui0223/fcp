#!/usr/bin/env python3
"""Join source-authenticated georeferenced floral interactions to frozen FCP cells.

This measures documented bee partner assemblages, not pollinator availability,
effective pollination or simultaneous flower/bee observations. All 4475 taxa
remain in the coverage ledger. No photo recolouring, no observer splits.
"""
import argparse,collections,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
from fcp_full4475_hypothesis_census_20261021 import (
    load_original,sample_climate,all_coords_ok,FRACTIONS,PHOTO_LABELS,distance_km,sha
)

RECORD=18303036
DOI="10.5281/zenodo.18303036"
FILE="GloBI_Curated.csv"
MD5="a8e280aad62f2f6d99ff00f84ef30cd1"
SOURCE_SHA="d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0"
ROWS=981982
CELL_M=100000
THIN_M=10000
MIN_PHOTOS=3
MIN_INCIDENCES=5
MIN_CELLS=6
MIN_TAXA=20
MIN_GENERA=10
SEED=20261204
BOOT=4999
TYPE={"visitsflowersof","pollinates","hasflowersvisitedby","pollinatedby","ispollinatedby"}
TRANS=Transformer.from_crs("EPSG:4326","EPSG:6933",always_xy=True)

def download(out):
    m=requests.get(f"https://zenodo.org/api/records/{RECORD}",timeout=(15,45))
    m.raise_for_status();m=m.json()
    assert int(m["id"])==RECORD and m["doi"]==DOI
    fs=[f for f in m["files"] if f["key"]==FILE];assert len(fs)==1
    f=fs[0];assert f["checksum"]=="md5:"+MD5 and 500_000_000<f["size"]<750_000_000
    u=f["links"].get("self") or f["links"].get("download");assert u.startswith("https://")
    dst=out/FILE
    h=hashlib.md5();s=hashlib.sha256();n=0
    with requests.get(u,stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        with dst.open("wb") as g:
            for b in r.iter_content(1<<20):
                n+=len(b);assert n<=f["size"];h.update(b);s.update(b);g.write(b)
    assert n==f["size"] and h.hexdigest()==MD5 and s.hexdigest()==SOURCE_SHA
    rec={"record":RECORD,"doi":DOI,"filename":FILE,"bytes":n,"md5":MD5,"sha256":s.hexdigest(),"url":u}
    print("FCP_BEE_SOURCE_AUTHENTICATED",json.dumps(rec),flush=True)
    return dst,rec

def xy(lat,lon):
    a,b=TRANS.transform(np.asarray(lon,float),np.asarray(lat,float))
    return np.asarray(a),np.asarray(b)

def read_bees(path,names):
    head=list(pd.read_csv(path,nrows=0,encoding="latin-1").columns)
    print("FCP_BEE_SOURCE_COLUMNS",json.dumps(head),flush=True)
    # Exact fields in the public release and its linked author R scripts.
    # Stop if a field cannot be identified unambiguously.
    required=["plant_species","bee_species","interactionTypeName","x","y"]
    assert set(required)<=set(head),("missing documented fields",head)
    opt=[c for c in ["id","plant_level","database","coordinated","taxonomy_status","ref","sourceCitation","referenceCitation","referenceUrl","sourceArchiveURI","sourceInstitutionCode","bee_genus","bee_family","continent"] if c in head]
    cols=required+opt
    type_counts=collections.Counter();rank_counts=collections.Counter()
    total=0;georef=0;hits=0;strict=0
    blocks=[]
    for d in pd.read_csv(path,usecols=cols,chunksize=75000,low_memory=False,encoding="latin-1"):
        total+=len(d)
        ty=d.interactionTypeName.fillna("").astype(str)
        type_counts.update(ty)
        if "plant_level" in d:rank_counts.update(d.plant_level.fillna("<missing>").astype(str))
        lon=pd.to_numeric(d.x,errors="coerce");lat=pd.to_numeric(d.y,errors="coerce")
        valid=lon.ge(-180)&lon.lt(180)&lat.gt(-86)&lat.lt(86)&~(lon.eq(0)&lat.eq(0))
        georef+=int(valid.sum())
        name=d.plant_species.fillna("").astype(str).str.strip()
        bee=d.bee_species.fillna("").astype(str).str.strip()
        direct=ty.str.lower().str.replace(r"[^a-z]","",regex=True).isin(TYPE)
        keep=valid&name.isin(names)&bee.str.fullmatch(r"[A-Z][A-Za-z.-]+ [a-z][A-Za-z.-]+")
        # Do not strip infraspecific labels or infer plant species from genus.
        if "plant_level" in d:
            # Metadata explicitly uses species_level; permit exact name rows
            # when source rank is missing only in the source-rank-free panel.
            keep &= d.plant_level.eq("species_level")
        hits+=int(keep.sum());keep &= direct;strict+=int(keep.sum())
        q=d.loc[keep,cols].copy()
        if not len(q):continue
        q["species"]=name[keep];q["bee"]=bee[keep]
        a,b=xy(lat[keep],lon[keep]);q["ix"]=np.floor(a/CELL_M).astype(int);q["iy"]=np.floor(b/CELL_M).astype(int)
        q["tx"]=np.floor(a/THIN_M).astype(int);q["ty"]=np.floor(b/THIN_M).astype(int)
        prov=[k for k in ("database","ref","sourceCitation","referenceCitation","referenceUrl","sourceArchiveURI","sourceInstitutionCode") if k in q]
        mark=np.zeros(len(q),bool)
        for k in prov:mark|=q[k].fillna("").astype(str).str.contains("inaturalist",case=False,regex=False).to_numpy()
        q["explicit_inaturalist"]=mark
        blocks.append(q[["species","bee","ix","iy","tx","ty","explicit_inaturalist"]])
    print("FCP_BEE_SOURCE_FILTER_COUNTS",json.dumps({"rows":total,"georef":georef,"exact_host_valid_coordinate":hits,
            "explicit_flower_or_pollination":strict,"interaction_types":dict(type_counts),"plant_level_counts":dict(rank_counts),"source_columns":head},allow_nan=False),flush=True)
    assert total==ROWS
    assert strict>0 and blocks,"no explicitly floral matched records; inspect source interaction labels"
    d=pd.concat(blocks,ignore_index=True)
    assert len(d)==strict
    return d,{"source_rows":total,"valid_geo_records":georef,"exact_host_valid_geo_bee_species_records":hits,
              "explicit_flower_or_pollination_records":strict,"interaction_types":dict(type_counts),"plant_level_counts":dict(rank_counts),
              "source_columns":head,"source_encoding":"latin-1 (byte-preserving decode of mixed/legacy text; ASCII name/type matching only)","explicit_inaturalist_records":int(d.explicit_inaturalist.sum())}

def photos(path,climate):
    raw,d=load_original(path)
    names=raw[["inat_taxon_id","species"]].drop_duplicates()
    assert len(names)==4475 and names.species.is_unique
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)].copy()
    q=sample_climate(q,climate)
    good=q[["BIO1","BIO5","BIO12","BIO14","BIO4","BIO15"]].notna().all(axis=1)
    q=q.loc[good].copy()
    a,b=xy(q.latitude,q.longitude);q["ix"]=np.floor(a/CELL_M).astype(int);q["iy"]=np.floor(b/CELL_M).astype(int)
    # Average sqrt-normalized palette and class probabilities. A pair
    # across cells measures expected photographic mismatch (or Hellinger)
    # between a random classified photo from each cell.
    for k in FRACTIONS: q["s_"+k]=np.sqrt(np.array([p[list(FRACTIONS).index(k)] for p in q.palette_norm9]))
    for k in PHOTO_LABELS:q["c_"+k]=q.morph.eq(k).astype(float)
    q["logBIO12"]=np.log1p(q.BIO12);q["logBIO14"]=np.log1p(q.BIO14)
    f=["s_"+k for k in FRACTIONS]+["c_"+k for k in PHOTO_LABELS]+["BIO1","BIO5","logBIO12","logBIO14","BIO4","BIO15","latitude","longitude"]
    g=q.groupby(["species","ix","iy"],sort=True)
    a=g[f].mean().join(g.size().rename("photo_n")).reset_index()
    return names,a,{"source_photos":len(raw),"classified_photos":len(d),"coordinate_climate_eligible_photos":len(q),"photo_species_cells":len(a)}

def partner_cells(d):
    # Collapse duplicate reports into one bee species × 10km fine cell ×
    # host incidence. This is a documentation unit, not a visit/event.
    q=d.drop_duplicates(["species","bee","tx","ty","ix","iy"]).copy()
    q["bee_genus"]=q.bee.str.split().str[0]
    g=q.groupby(["species","ix","iy"],sort=True)
    out=g.agg(bee_incidence_n=("bee","size"),bee_species_n=("bee","nunique"),bee_genera_n=("bee_genus","nunique")).reset_index()
    return q,out

def standardized(x):
    sd=x.std(axis=0)
    return (x-x.mean(axis=0))/np.where(sd>1e-12,sd,1.)

def estimate(join,units):
    rows=[];rng=np.random.default_rng(SEED)
    for sp,g in join.groupby("species",sort=True):
        if len(g)<MIN_CELLS:continue
        g=g.sort_values(["ix","iy"]).reset_index(drop=True)
        u,v=np.triu_indices(len(g),1)
        # Fixed equal-size rarefaction, averaged over 32 draws. Select
        # incidences without replacement, then compute genus distributions.
        # Use common taxa set and all genera; no species-specific threshold.
        pool=units[units.species.eq(sp)]
        by={(int(i),int(j)):x.bee_genus.to_numpy() for (i,j),x in pool.groupby(["ix","iy"])}
        lv=sorted(set(pool.bee_genus));idx={k:i for i,k in enumerate(lv)}
        a=np.zeros((32,len(g),len(lv)),float)
        for t,row in enumerate(g.itertuples()):
            s=np.array([idx[k] for k in by[(row.ix,row.iy)]],int);assert len(s)>=MIN_INCIDENCES
            for j in range(32):
                z=rng.choice(s,MIN_INCIDENCES,replace=False)
                a[j,t]=np.bincount(z,minlength=len(lv))/MIN_INCIDENCES
        bee=(1-(np.sqrt(a[:,u])*np.sqrt(a[:,v])).sum(-1)).mean(0)
        cat=1-(g[["c_"+k for k in PHOTO_LABELS]].to_numpy()[u]*g[["c_"+k for k in PHOTO_LABELS]].to_numpy()[v]).sum(1)
        cont=1-(g[["s_"+k for k in FRACTIONS]].to_numpy()[u]*g[["s_"+k for k in FRACTIONS]].to_numpy()[v]).sum(1)
        dist=distance_km(g.latitude.to_numpy(),g.longitude.to_numpy(),u,v)
        temp=standardized(g[["BIO1","BIO5","BIO4"]].to_numpy(float));moist=standardized(g[["logBIO12","logBIO14","BIO15"]].to_numpy(float))
        td=np.sqrt(((temp[u]-temp[v])**2).mean(1));md=np.sqrt(((moist[u]-moist[v])**2).mean(1))
        effort=np.log1p(g.bee_incidence_n.to_numpy(float));pe=np.log1p(g.photo_n.to_numpy(float))
        z=np.column_stack([np.ones(len(u)),np.log1p(dist),td,md,(effort[u]+effort[v])/2,np.abs(effort[u]-effort[v]),(pe[u]+pe[v])/2])
        # Rank-aware nuisance projection. Require residual degrees of
        # freedom and nontrivial predictor variation. Pair dependence is
        # not used to construct pair-level standard errors.
        q,s,_=np.linalg.svd(z,full_matrices=False)
        rank=int((s>s[0]*max(z.shape)*np.finfo(float).eps*10).sum());q=q[:,:rank]
        x=bee-q@(q.T@bee)
        if len(x)-rank-1<7 or np.std(x)<.025:continue
        denom=float(x@x);out={"species":sp,"genus":sp.split()[0],"cells":len(g),"pairs":len(x),"predictor_residual_sd":float(np.std(x))}
        for k,y in [("categorical",cat),("continuous",cont)]:
            r=y-q@(q.T@y);out[k]=float(x@r/denom)
        rows.append(out)
    r=pd.DataFrame(rows,columns=["species","genus","cells","pairs","predictor_residual_sd","categorical","continuous"])
    s={"taxa":len(r),"genera":int(r.genus.nunique()),"eligible_cells":int(r.cells.sum()),"pairs_descriptive":int(r.pairs.sum()),"effects":{}}
    for k in ["categorical","continuous"]:
        v=r[k].to_numpy(float);e={"mean":float(v.mean()) if len(v) else None,"positive":int((v>0).sum()),"negative":int((v<0).sum()),"family2_interval":None}
        if len(r)>=MIN_TAXA and r.genus.nunique()>=MIN_GENERA:
            blocks=[x[k].to_numpy(float) for _,x in r.groupby("genus")];rr=np.random.default_rng(SEED+10)
            draws=[np.concatenate([blocks[i] for i in rr.integers(len(blocks),size=len(blocks))]).mean() for _ in range(BOOT)]
            e["family2_interval"]=np.quantile(draws,[.0125,.9875]).tolist()
        s["effects"][k]=e
    s["status"]="estimable_exploratory" if len(r)>=MIN_TAXA and r.genus.nunique()>=MIN_GENERA else "insufficient_multitaxon_support"
    return r,s

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","climate","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    scratch=a.out.parent/"source";scratch.mkdir(exist_ok=True)
    names,panel,pcov=photos(a.photos,a.climate)
    path,src=download(scratch)
    b,bcov=read_bees(path,set(names.species))
    units,cells=partner_cells(b)
    joined=panel.merge(cells,on=["species","ix","iy"],how="inner",validate="one_to_one")
    eligible=joined[joined.photo_n.ge(MIN_PHOTOS)&joined.bee_incidence_n.ge(MIN_INCIDENCES)].copy()
    cover=names.copy()
    for name,df in [("photo_cells",panel),("documented_bee_cells",cells),("overlap_cells",joined),("eligible_cells",eligible)]:
        cover[name]=cover.species.map(df.groupby("species").size()).fillna(0).astype(int)
    assert len(cover)==4475 and cover.inat_taxon_id.is_unique
    counts={"source_exact_host_species":int(b.species.nunique()),"incidence_units":len(units),
            "bee_species":int(units.bee.nunique()),"documented_host_cells":len(cells),
            "overlap_host_cells":len(joined),"overlap_taxa":int(joined.species.nunique()),
            "eligible_host_cells":len(eligible),"eligible_taxa":int(eligible.species.nunique()),
            "taxa_ge6_eligible_cells":int(cover.eligible_cells.ge(MIN_CELLS).sum())}
    print("FCP_BEE_GEOGRAPHIC_SUPPORT",json.dumps(counts),flush=True)
    r,s=estimate(eligible,units)
    cover.to_csv(a.out/"species_coverage_4475.csv",index=False)
    r.to_csv(a.out/"species_contrasts.csv",index=False)
    j={"stage":"Exploratory regional recorded bee-partner turnover and within-species photo-colour difference",
       "source":src,"source_article_doi":"10.1038/s41597-026-06970-5","photo_source_sha256":sha(a.photos),
       "climate_sha256":sha(a.climate),"photo_coverage":pcov,"interaction_coverage":bcov,"joined_coverage":counts,
       "primary":s,
       "scope":"100 km EPSG6933 equal-area cells, exact host binomial match, classified photo coordinates accuracy <=5 km and complete frozen WorldClim normals. Georeferenced explicitly flower-related GloBI interactions only; collapse bee species × 10 km cell × host, rarefy to five incidence units per eligible cell for 32 draws and compute mean genus Hellinger squared. At least three classified photos per cell, five bee incidence units, six eligible cells per species. Pair expected four-category mismatch and continuous squared Hellinger vs bee composition, controlling geographic distance, species-standardized thermal and moisture distances and log effort covariates. Taxon point coefficients equally weighted; genus bootstrap family-of-two interval only if >=20 species and >=10 genera, no pair-independent inference. Shared iNaturalist provenance potentially present; explicit source mentions counted but no independent-photo claim. Records not time matched, native status and interaction coordinate accuracy not harmonized. Source biased geographically and taxonomically, recorded associations not effective pollination or exhaustive availability. Unknown/no records not treated as no bees. No causal selection, no biological morph claim, no new observer split. Source and outcome support gate; do not relax cutoffs if sparse."}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_BEE_PARTNER_GEOGRAPHY_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
