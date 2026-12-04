#!/usr/bin/env python3
"""Coverage-only audit; never opens colour outcomes for inference."""
import argparse,collections,hashlib,json,re,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from fcp_geographic_bee_partner_turnover_20261204 import photos,xy,sha

ARTICLE=21709757
FILE_ID=69213001
ARTICLE_VERSION=11
PUBLISHED_MD5="0547be49ed212328c2d37a8c91679d16"
SOURCE_SHA256="328a5116a6337d360af7f43cd482dca57220d83a0afdf6c8cc4609391d608b0b"
SOURCE_BYTES=560748598
CSV_BYTES=6949762836
FILENAME="05_cleaned_database_2024-02-15_v1_3_4.csv.zip"
AUTHOR_URL="https://github.com/jbdorey/BeeBDC/blob/main/vignettes/articles/dataNews.Rmd"
MIN_PHOTOS=3
MIN_BEE_UNITS=20
MIN_FINE_CELLS=3
MIN_CELLS=6
MIN_TAXA=20
MIN_GENERA=10

def get_json(url):
    r=requests.get(url,timeout=(20,90));r.raise_for_status();return r.json()

def acquire(scratch):
    a=get_json(f"https://api.figshare.com/v2/articles/{ARTICLE}/versions/{ARTICLE_VERSION}")
    assert int(a["id"])==ARTICLE and a["is_public"] and int(a["version"])==ARTICLE_VERSION
    fs=[f for f in a["files"] if int(f["id"])==FILE_ID]
    # File is fixed by author release notes; never fall back to an older file.
    assert len(fs)==1,("corrected file absent from current public article metadata",[(f["id"],f["name"]) for f in a["files"]])
    f=fs[0];assert f["name"]==FILENAME,f
    md5=f.get("computed_md5") or f.get("supplied_md5")
    assert md5==PUBLISHED_MD5
    if f.get("supplied_md5") and f.get("computed_md5"):
        assert f["supplied_md5"]==f["computed_md5"]
    size=int(f["size"]);assert size==SOURCE_BYTES
    url=f"https://open.flinders.edu.au/ndownloader/files/{FILE_ID}"
    receipt={"article_id":ARTICLE,"article_version":a.get("version"),"doi":a.get("doi"),
        "title":a.get("title"),"license":a.get("license"),"author_release_notes":AUTHOR_URL,
        "file_id":FILE_ID,"name":FILENAME,"bytes":size,"published_md5":md5,"url":url}
    print("FCP_BEEBDC_METADATA",json.dumps(receipt),flush=True)
    path=scratch/FILENAME;m=hashlib.md5();s=hashlib.sha256();n=0
    with requests.get(url,stream=True,timeout=(30,120)) as r:
        r.raise_for_status()
        with path.open("wb") as h:
            for b in r.iter_content(1<<20):
                if not b:continue
                n+=len(b);assert n<=size
                m.update(b);s.update(b);h.write(b)
    assert n==size and m.hexdigest()==md5 and s.hexdigest()==SOURCE_SHA256
    receipt["observed_sha256"]=s.hexdigest()
    print("FCP_BEEBDC_AUTHENTICATED",json.dumps(receipt),flush=True)
    return path,receipt

def seek_csv_start(f):
    # Latin-1 is a byte-preserving view, not a claim about native encoding.
    # Skip a possible UTF-8 BOM; all selection tokens and accepted names are ASCII.
    prefix=f.read(3)
    f.seek(3 if prefix==b"\xef\xbb\xbf" else 0)
    return f

def occurrences(path):
    counts=collections.Counter();basis=collections.Counter();ranks=collections.Counter()
    blocks=[]
    with zipfile.ZipFile(path) as z:
        members=[f for f in z.infolist() if not f.is_dir() and f.filename.lower().endswith(".csv") and "__MACOSX" not in f.filename]
        print("FCP_BEEBDC_ZIP_INVENTORY",json.dumps([{"name":x.filename,"size":x.file_size,"crc32":x.CRC} for x in z.infolist()][:100]),flush=True)
        assert len(members)==1,("ambiguous CSV members",[x.filename for x in members])
        member=members[0]
        assert member.file_size==CSV_BYTES and member.CRC==2452107638
        with z.open(member) as f:head=list(pd.read_csv(seek_csv_start(f),nrows=0,encoding="latin-1").columns)
        print("FCP_BEEBDC_COLUMNS",json.dumps(head),flush=True)
        required=["scientificName","genus","decimalLatitude","decimalLongitude","basisOfRecord"]
        assert set(required)<=set(head),("missing documented fields",required,head)
        extra=[x for x in ["taxonRank","occurrenceStatus","datasetName","institutionCode","collectionCode","occurrenceID","references","recordedBy","dataSource","database_id","verbatimScientificName"] if x in head]
        prov=[x for x in extra if x not in ["taxonRank","occurrenceStatus","verbatimScientificName"]]
        with z.open(member) as f:
            for d in pd.read_csv(seek_csv_start(f),usecols=required+extra,chunksize=200000,dtype=str,encoding="latin-1",keep_default_na=False):
                counts["all_rows"]+=len(d)
                bo=d.basisOfRecord.str.lower().str.replace(r"[^a-z]","",regex=True)
                basis.update(bo)
                specimen=bo.eq("preservedspecimen")
                counts["preserved_specimen_rows"]+=int(specimen.sum())
                lat=pd.to_numeric(d.decimalLatitude,errors="coerce")
                lon=pd.to_numeric(d.decimalLongitude,errors="coerce")
                coords=lat.gt(-86)&lat.lt(86)&lon.ge(-180)&lon.lt(180)&~(lat.eq(0)&lon.eq(0))
                counts["valid_coordinate_rows"]+=int(coords.sum())
                # Authors note genus-only records misassigned species in old release.
                # Corrected archive only. Require a binomial prefix and exact agreement with genus.
                nm=d.scientificName.str.strip().str.extract(r"^([A-Z][A-Za-z.-]+) ([a-z][a-z-]+)(?: |$)")
                name=nm[0].fillna("")+" "+nm[1].fillna("")
                tax=nm.notna().all(axis=1)&nm[0].eq(d.genus.str.strip())
                if "taxonRank" in d:
                    rank=d.taxonRank.str.lower().str.strip();ranks.update(rank)
                    tax &= rank.eq("species")
                # Explicitly genus-only original names are not accepted as species.
                if "verbatimScientificName" in d:
                    old=d.verbatimScientificName.str.strip()
                    genus_only=old.str.fullmatch(r"[A-Z][A-Za-z.-]+(?: \([A-Z][A-Za-z.-]+\))?")
                    tax &= ~genus_only
                counts["species_name_eligible_rows"]+=int(tax.sum())
                inat=np.zeros(len(d),bool)
                for k in prov:inat|=d[k].str.contains("inaturalist",case=False,regex=False).to_numpy()
                counts["explicit_inaturalist_rows"]+=int(inat.sum())
                keep=specimen&coords&tax&~inat
                if "occurrenceStatus" in d:
                    keep &= ~d.occurrenceStatus.str.strip().str.lower().eq("absent")
                counts["strict_rows"]+=int(keep.sum())
                if not keep.any():continue
                x,y=xy(lat[keep],lon[keep])
                q=pd.DataFrame({"bee":name[keep].to_numpy(),
                    "ix":np.floor(x/100000).astype("int32"),"iy":np.floor(y/100000).astype("int32"),
                    "tx":np.floor(x/10000).astype("int32"),"ty":np.floor(y/10000).astype("int32")})
                blocks.append(q.drop_duplicates())
        assert counts["all_rows"]>0
    print("FCP_BEEBDC_ROW_AUDIT",json.dumps({"counts":dict(counts),"basis_of_record":dict(basis),"taxon_rank":dict(ranks),"provenance_fields":prov,"columns":head}),flush=True)
    if not blocks:
        q=pd.DataFrame(columns=["bee","ix","iy","tx","ty"])
    else:q=pd.concat(blocks,ignore_index=True).drop_duplicates()
    q["bee_genus"]=q.bee.str.split().str[0]
    g=q.groupby(["ix","iy"],sort=True)
    cell=g.agg(bee_units=("bee","size"),bee_species=("bee","nunique"),bee_genera=("bee_genus","nunique")).reset_index()
    fine=q.drop_duplicates(["ix","iy","tx","ty"]).groupby(["ix","iy"]).size().rename("fine_cells").reset_index()
    cell=cell.merge(fine,on=["ix","iy"],validate="one_to_one")
    genus_incidence=q.groupby(["ix","iy","bee_genus"],sort=True).size().rename("incidence_units").reset_index()
    assert int(genus_incidence.incidence_units.sum())==len(q)
    return cell,genus_incidence,{"source_encoding":"latin-1 byte-preserving view of authenticated mixed-encoding bytes; eligibility uses ASCII fields/tokens", "row_counts":dict(counts),"basis_of_record":dict(basis),"taxon_rank":dict(ranks),
        "provenance_fields":prov,"columns":head,"incidence_units":len(q),"bee_species":int(q.bee.nunique()),
        "bee_genera":int(q.bee_genus.nunique()),"regional_cells":len(cell)}

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","climate","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    scratch=a.out.parent/"source";scratch.mkdir(exist_ok=True)
    path,src=acquire(scratch)
    cells,genus_incidence,bcov=occurrences(path)
    # Reuse frozen photo support only. Immediately discard all colour columns.
    names,panel,pcov=photos(a.photos,a.climate)
    panel=panel[["species","ix","iy","photo_n"]]
    eligible=cells.loc[cells.bee_units.ge(MIN_BEE_UNITS)&cells.fine_cells.ge(MIN_FINE_CELLS)]
    joined=panel.loc[panel.photo_n.ge(MIN_PHOTOS)].merge(eligible,on=["ix","iy"],how="inner",validate="many_to_one")
    cover=names.copy()
    for k,d in [("photo_cells",panel),("photo_cells_ge3",panel[panel.photo_n.ge(MIN_PHOTOS)]),("matched_cells",joined)]:
        cover[k]=cover.species.map(d.groupby("species").size()).fillna(0).astype(int)
    assert len(cover)==4475 and cover.inat_taxon_id.is_unique
    good=cover.loc[cover.matched_cells.ge(MIN_CELLS)]
    support={"eligible_bee_cells":len(eligible),"matched_plant_cells":len(joined),"matched_plant_taxa":int(joined.species.nunique()),
        "matched_distinct_geographic_cells":len(joined[["ix","iy"]].drop_duplicates()),"taxa_ge6_matched_cells":len(good),
        "genera_ge6_matched_cells":int(good.species.str.split().str[0].nunique())}
    enough=len(good)>=MIN_TAXA and support["genera_ge6_matched_cells"]>=MIN_GENERA
    j={"stage":"Coverage only for a corrected specimen-based bee occurrence pool",
        "source":src,"photo_sha256":sha(a.photos),"climate_sha256":sha(a.climate),"photo_coverage":pcov,
        "bee_occurrence_coverage":bcov,"matched_support":support,
        "status":"coverage_gate_pass_only" if enough else "insufficient_coverage",
        "scope":"Preserved specimens only, valid coordinate, species name matching genus, species rank if available; no explicit iNaturalist or explicitly genus-only original names. One bee species × 10 km fine cell incidence, grouped in 100 km EPSG:6933 cells. Require >=20 units, >=3 fine cells, >=3 classified focal photographs, >=6 matched regional cells per plant; >=20 taxa and >=10 genera for an initial coverage gate. No colour effects fitted. Presence-only, historical and taxonomic/geographic sampling bias remain; not pollinator availability, realized interactions, effective pollination or causal selection. Coverage pass is not final inferential support."}
    cover.to_csv(a.out/"species_coverage_4475.csv",index=False)
    cells.to_csv(a.out/"bee_cell_coverage.csv",index=False)
    genus_incidence.to_csv(a.out/"bee_genus_incidence_by_cell.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    joined.to_csv(a.out/"matched_plant_cell_coverage.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_BEEBDC_COVERAGE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
