#!/usr/bin/env python3
"""Acquire remaining 96 fixed single-photo slots from the prior blinded review queue.

The image manifest and contact sheets contain no classifier label, taxon,
source stratum, or climate information. The original unblinding key is not
read. A single AI visual reader is not a human botanical validation.
Only currently CC0/CC BY photographs with confirmed exact photo IDs and
attribution are copied. Keep unavailable slots; never replace them.
"""
import argparse,base64,hashlib,io,json,re,time,zipfile
from pathlib import Path
from urllib.parse import urlparse
import numpy as np
import pandas as pd
import requests
from PIL import Image,ImageOps,ImageDraw,ImageFont

FORMS_SHA="ea3d4a5f63b435e959185806841cee8beaa059784993f9794894c2057b16f127"
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
FORM="reviewer_A_geographic_singles_blank.csv"
START=32
N=96
SHEET_N=8
ALLOWED={"cc0","cc-by"}
API="https://api.inaturalist.org/v1/observations"
HOSTS={"inaturalist-open-data.s3.amazonaws.com","static.inaturalist.org"}
SESSION=requests.Session()
SESSION.headers.update({"User-Agent":"FCP open-petal research audit / public photo metadata; limited requests"})

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def get(url,params=None):
    r=SESSION.get(url,params=params,timeout=(10,25))
    r.raise_for_status()
    return r

def batch_metadata(ids):
    data={}
    for start in range(0,len(ids),12):
        batch=ids[start:start+12]
        try:
            d=get(API,{"id":",".join(map(str,batch)),"per_page":len(batch)}).json()
            for o in d["results"]:
                if int(o["id"]) not in batch:continue
                data[int(o["id"])]=o.get("photos",[])
        except Exception as e:
            print("FCP_PHOTO_METADATA_BATCH_FAILURE",start,type(e).__name__,flush=True)
        time.sleep(1.1)
    return data

def fetch_photo(row,metadata):
    rec={"slot":row["slot"],"blind_id":row["blind_id"],"photo_id":row["photo_id"],
         "photo_page":row["photo_page"],"status":"metadata_unavailable"}
    obs=metadata.get(row["observation_id"],[])
    hits=[p for p in obs if int(p["id"])==row["photo_id"]]
    if len(hits)!=1:return rec,None
    p=hits[0]
    license=str(p.get("license_code") or "").lower()
    attribution=str(p.get("attribution") or "")
    rec.update(license=license,attribution=attribution)
    if license not in ALLOWED or not attribution:
        rec["status"]="license_not_eligible"
        return rec,None
    url=str(p.get("url") or "")
    parsed=urlparse(url)
    if parsed.scheme!="https" or parsed.hostname not in HOSTS:
        rec["status"]="unexpected_photo_url";return rec,None
    if not re.search(r"/photos/"+str(row["photo_id"])+r"/(?:square|thumb|small|medium|large|original)\.",parsed.path):
        rec["status"]="photo_url_identity_mismatch";return rec,None
    # iNat documents replacement of the size qualifier, not the extension.
    url=re.sub(r"/(?:square|thumb|small|medium|large|original)(?=\.[A-Za-z]+(?:\?|$))","/large",url)
    try:
        response=get(url)
        assert urlparse(response.url).hostname in HOSTS
        b=response.content
        assert 0<len(b)<=10_000_000
        im=Image.open(io.BytesIO(b));im.load()
        im=ImageOps.exif_transpose(im).convert("RGB")
        rec.update(status="image_acquired",url=url,sha256=hashlib.sha256(b).hexdigest(),
                   source_width=im.width,source_height=im.height,bytes=len(b))
        return rec,(im,b)
    except Exception as e:
        rec.update(status="image_unavailable",error_type=type(e).__name__)
        return rec,None

def font(n):
    try:return ImageFont.truetype("DejaVuSans.ttf",n)
    except OSError:return ImageFont.load_default()

def sheet(rows,images):
    # Neutral background; no crop, colour manipulation or generated image.
    W,H=340,375
    out=Image.new("RGB",(4*W,2*H),"#f4f4f4")
    d=ImageDraw.Draw(out)
    for k,r in enumerate(rows):
        x,y=(k%4)*W,(k//4)*H
        d.rectangle((x+2,y+2,x+W-3,y+H-3),fill="#ffffff",outline="#d0d0d0")
        d.text((x+10,y+8),f"Slot {r['slot']:02d}",font=font(23),fill="#111111")
        im=images.get(r["slot"])
        if im is not None:
            t=ImageOps.contain(im,(W-18,H-65),Image.Resampling.LANCZOS)
            out.paste(t,(x+(W-t.width)//2,y+40+(H-65-t.height)//2))
            d.text((x+10,y+H-20),r["license"].upper()+" · credit in manifest",font=font(12),fill="#555555")
        else:d.text((x+10,y+H//2),"Image unavailable",font=font(18),fill="#777777")
    return out

def main():
    p=argparse.ArgumentParser()
    for k in ("forms","photos","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.forms)==FORMS_SHA and digest(a.photos)==PHOTO_SHA
    with zipfile.ZipFile(a.forms) as z:
        names=[n for n in z.namelist() if Path(n).name==FORM];assert len(names)==1
        form=pd.read_csv(io.BytesIO(z.read(names[0])),keep_default_na=False)
    assert len(form)==128 and form.blind_id.is_unique
    assert all(not form[k].astype(str).str.len().any() for k in form if k not in ("reviewer","blind_id","photo_page"))
    q=form.iloc[START:START+N][["blind_id","photo_page"]].copy()
    q["photo_id"]=q.photo_page.str.extract(r"^https://www\.inaturalist\.org/photos/(\d+)$")[0].astype(int)
    q["slot"]=np.arange(START+1,START+N+1)
    d=pd.read_csv(a.photos,usecols=["photo_id","observation_id"],low_memory=False)
    assert len(d)==447500 and d.photo_id.is_unique
    q=q.merge(d.loc[d.photo_id.isin(q.photo_id)],on="photo_id",how="left",validate="one_to_one").sort_values("slot")
    assert len(q)==N and q.photo_id.is_unique
    q["observation_id"]=pd.to_numeric(q.observation_id,errors="coerce").fillna(-1).astype(int)
    md=batch_metadata(sorted(set(q.observation_id[q.observation_id>0])))
    records=[];images={}
    (a.out/"source_images").mkdir(exist_ok=True)
    for row in q.to_dict("records"):
        r,b=fetch_photo(row,md)
        if b is not None:
            im,raw=b;images[r["slot"]]=im
            ext=Image.open(io.BytesIO(raw)).format.lower()
            (a.out/"source_images"/f"slot_{r['slot']:02d}.{ext}").write_bytes(raw)
        records.append(r)
        time.sleep(.35)
    pages=[]
    for start in range(0,N,SHEET_N):
        page=(START+start)//SHEET_N+1
        im=sheet(records[start:start+SHEET_N],images)
        buf=io.BytesIO();im.save(buf,format="JPEG",quality=87,optimize=True)
        b=buf.getvalue()
        name=f"blind_page_{page:02d}.jpg"
        (a.out/name).write_bytes(b)
        pages.append({"page":page,"file":name,"sha256":hashlib.sha256(b).hexdigest(),
                      "slots":[r["slot"] for r in records[start:start+SHEET_N]]})
        # Make actual contact-sheet pixels available in the job log for
        # a vision-capable AI reader. Only licensed copies, no source labels.
        if not any(r['slot'] in images for r in records[start:start+SHEET_N]):continue
        enc=base64.b64encode(b).decode("ascii")
        chunks=[enc[i:i+4096] for i in range(0,len(enc),4096)]
        for k,ch in enumerate(chunks):
            print(f"FCP_BLIND_PETAL_PAGE {page:02d} {k:04d} {len(chunks):04d} {ch}",flush=True)
    result={"stage":"blinded image acquisition only","forms_sha256":FORMS_SHA,"photo_sha256":PHOTO_SHA,
            "source_form":FORM,"slots":N,"selection":"rows 33–128 of previously randomized reviewer A singleton queue, preserving first 32 separately",
            "allowed_licenses":sorted(ALLOWED),"image_status_counts":pd.Series([r["status"] for r in records]).value_counts().to_dict(),
            "pages":pages,"manifest":records,
            "scope":"Current public photo version by exact original photo ID, not archived measurement pixels. Images resized only for contact sheets; source bytes and credits retained in artifact. No original colour, classifiability, climate, species, or investigator key accessed. No human labels or AI labels produced by this workflow."}
    (a.out/"blind_manifest.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_BLIND_PETAL_INTAKE_COMPLETE",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
