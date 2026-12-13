#!/usr/bin/env python3
"""Independent single-species field/genomic bridge using explicit archival IDs."""
import argparse,hashlib,io,json,re
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
from cyvcf2 import VCF
BASE="https://raw.githubusercontent.com/singhal/farinosa/8e62f29101f8836527dd8317637012500af54f8a/"
FIELD="data/black_yellow.cleaned11Sept23.csv"
VCFF="data/Encelia_farinosa.qual_filtered20.cov_filtered_min5_max5x.af0.0_miss0.5.vcf.gz"
SHA_FIELD="54a5fd389e3bd1850adf7cdab2089768ed1d3de6effba1dac09503e3aa45ecba"
SHA_VCF="f46c0f2ce113fa243de2f841a0298fd57f9c6921d4aba47807c1b99f10a602d1"
# Explicit transcription of named FAR references in source field notes.
# Only a field-record link, not an individual coordinate or colour assignment.
MAP={15:[1,2],16:[4,5,6,7],17:[8,9,10,11],18:[16,17,18],19:[19,20,21],
20:[22,23],21:[24,25],22:[26,27,28,29],23:[30],24:[31],25:[32],26:[33],
27:[34],28:[35],29:[36],30:[37,38,39],31:[40,41,42],32:[43,44,45],
33:[46,47],34:[48],35:[49,50],36:[51],37:[52,53],38:[54,55],39:[56],
41:[57],42:[58],47:[59],52:[60],57:[61],62:[62],65:[63,64],68:[65],
69:[66],75:[67],78:[68],86:[70,71,72,73],89:[74,75],95:[76],97:[77],
98:[79],99:[78],100:[80]}
EXCLUDE={"FAR09","FAR10","FAR03"} # original Figure2/3 exclusion; FAR03 explicitly not flowering in row15.
MIN_SITES=10;MIN_LOCI=500
def sha(b):return hashlib.sha256(b).hexdigest()
def download(url,p,expected):
    with requests.get(url,timeout=(20,90),stream=True) as r:
        r.raise_for_status()
        with p.open("wb") as f:
            for x in r.iter_content(1024*1024):f.write(x)
    assert sha(p.read_bytes())==expected,p
def manifest(out):
    # Separate public archival access route, not Dryad authentication bypass.
    endpoints=[("ena","https://www.ebi.ac.uk/ena/portal/api/filereport",{"accession":"PRJNA1109372","result":"read_run","fields":"run_accession,sample_accession,sample_alias,library_name,scientific_name","format":"tsv"}),
    ("ncbi","https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo",{"acc":"PRJNA1109372"})]
    attempts=[]
    for label,url,params in endpoints:
        try:
            r=requests.get(url,params=params,timeout=(12,25))
            attempts.append({"source":label,"status":r.status_code,"sha256":sha(r.content),"bytes":len(r.content)})
            if r.status_code!=200:continue
            t=pd.read_csv(io.BytesIO(r.content),sep="\t" if label=="ena" else ",",dtype=str)
            c=[x for x in ("sample_alias","library_name","SampleName","LibraryName") if x in t]
            run="run_accession" if label=="ena" else "Run"
            sam="sample_accession" if label=="ena" else "BioSample"
            org="scientific_name" if label=="ena" else "ScientificName"
            if not c or not {run,sam,org}<=set(t):continue
            rows=[]
            for _,h in t.iterrows():
                ids=set()
                for k in c:
                    m=re.fullmatch(r"FAR0*(\d+)",str(h[k]).strip())
                    if m:ids.add("FAR"+str(int(m.group(1))).zfill(2))
                if len(ids)!=1 or str(h[org]).strip()!="Encelia farinosa":continue
                rows.append({"sample_id":ids.pop(),"run":h[run],"archive_sample":h[sam]})
            m=pd.DataFrame(rows)
            if len(m)!=46 or m.sample_id.nunique()!=46 or m.archive_sample.nunique()!=46 or m.run.nunique()!=46:continue
            m.to_csv(out/"archive_identity_46.csv",index=False)
            return m,attempts
        except (requests.RequestException,ValueError,KeyError,AttributeError) as e:
            attempts.append({"source":label,"failure":type(e).__name__})
    return None,attempts
def haversine(a,b):
    a=np.deg2rad(np.asarray(a));b=np.deg2rad(np.asarray(b))
    h=np.sin((a[...,0]-b[...,0])/2)**2+np.cos(a[...,0])*np.cos(b[...,0])*np.sin((a[...,1]-b[...,1])/2)**2
    return 6371.0088*2*np.arcsin(np.sqrt(np.clip(h,0,1)))
def fit_predict(train,test,features):
    X=train[features].to_numpy(float);Z=test[features].to_numpy(float)
    sd=X.std(0)
    if np.any(sd<=1e-12):return None
    mu=X.mean(0);X=np.column_stack([np.ones(len(X)),(X-mu)/sd]);Z=np.column_stack([np.ones(len(Z)),(Z-mu)/sd])
    b,_,rank,s=np.linalg.lstsq(X,train.colour_gap.to_numpy(),rcond=None)
    if rank!=X.shape[1] or s[-1]/s[0]<1e-8:return None
    return np.clip(Z@b,0,1)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();out=a.out
    out.mkdir(parents=True,exist_ok=True)
    m,attempts=manifest(out)
    j={"stage":"Encelia independent archive identity and explicit field-record bridge","source_project":"PRJNA1109372","manifest_attempts":attempts,"field_sha256":SHA_FIELD,"vcf_sha256":SHA_VCF,"status":"archive_identity_unavailable","scope":"One source species, disk-floret field count proportions and genome-wide RAD dosage distance. Not the FCP white axis, individual colour, neutral Fst, direct atlas pixel validation, causal selection, or macroecological replication."}
    def finish():
        (out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
        print("FCP_ENCELIA_FIELD_LINK_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
    if m is None:finish();return
    f=out.parent/"field.csv";v=out.parent/"source.vcf.gz"
    download(BASE+FIELD,f,SHA_FIELD);download(BASE+VCFF,v,SHA_VCF)
    field=pd.read_csv(f)
    assert len(field)==111 and field.observation.is_unique and field.black.sum()==2205 and field.yellow.sum()==801
    ids=[("FAR"+str(k).zfill(2),r) for r,kk in MAP.items() for k in kk]
    link=pd.DataFrame(ids,columns=["sample_id","observation"])
    assert link.sample_id.is_unique and set(link.observation)<=set(field.observation)
    # Record actual field notes for auditing the explicit transcription.
    link=link.merge(field[["observation","region","notes","latitude","longitude"]],on="observation",validate="many_to_one")
    vcf=VCF(str(v))
    assert len(vcf.samples)==75 and len(set(vcf.samples))==75
    m=m.merge(link,on="sample_id",how="left",validate="one_to_one")
    m["in_vcf"]=m.sample_id.isin(vcf.samples)
    m["excluded"]=m.sample_id.isin(EXCLUDE)
    m["admitted"]=m.in_vcf & ~m.excluded & m.observation.notna()
    m.to_csv(out/"sample_field_link_audit.csv",index=False)
    j.update(archive_samples=len(m),archive_in_vcf=int(m.in_vcf.sum()),excluded_named=int(m.excluded.sum()),explicit_field_links=int(m.observation.notna().sum()),admitted_genotypes=int(m.admitted.sum()),unlinked_ids=m.loc[~m.admitted,"sample_id"].tolist())
    # Original paper used nearest-neighbour (<5 km) grouping of field counts.
    coords=field[["latitude","longitude"]].to_numpy(float)
    D=haversine(coords[:,None,:],coords[None,:,:])
    field["site"]=fcluster(linkage(squareform(D,checks=False),method="single"),t=5.,criterion="distance")
    sites=field.groupby("site").agg(lat=("latitude","mean"),lon=("longitude","mean"),black=("black","sum"),yellow=("yellow","sum"),field_rows=("observation","size")).reset_index()
    sites["black_fraction"]=sites.black/(sites.black+sites.yellow)
    m=m.merge(field[["observation","site"]],on="observation",how="left",validate="many_to_one")
    e=m[m.admitted].copy()
    nsites=e.site.nunique()
    j.update(field_groups=len(sites),genotype_supported_groups=int(nsites),status="insufficient_site_support")
    sites=sites.merge(e.groupby("site").size().rename("genotypes"),on="site",how="left").fillna({"genotypes":0})
    sites.to_csv(out/"field_site_counts.csv",index=False)
    if nsites<MIN_SITES or len(e)<20:finish();return
    admitted=e.sample_id.tolist()
    vcf.close();vcf=VCF(str(v),samples=admitted)
    assert set(vcf.samples)==set(admitted)
    e=e.set_index("sample_id").loc[vcf.samples].reset_index()
    # First qualifying biallelic SNP per contig in file order, without colour.
    # The contigs are a thinning unit; linkage independence is not assumed.
    seen=set();loci=[];sites_scanned=0
    for rec in vcf:
        sites_scanned+=1
        if rec.CHROM in seen or rec.FILTER not in (None,"PASS",".") or len(rec.REF)!=1 or len(rec.ALT)!=1 or rec.ALT[0] not in ("A","C","G","T") or rec.REF not in ("A","C","G","T"):continue
        g=np.asarray(rec.genotypes,dtype=int)[:,:2]
        ok=np.isin(g,[0,1]).all(1)
        if ok.mean()<.8:continue
        d=np.where(ok,g.sum(1),-1)
        af=d[ok].mean()/2
        if min(af,1-af)<.05:continue
        seen.add(rec.CHROM);loci.append(d)
    vcf.close()
    j.update(scanned_records=sites_scanned,thinned_snps=len(loci),status="insufficient_locus_support")
    if len(loci)<MIN_LOCI:finish();return
    G=np.asarray(loci,dtype=float).T
    G[G<0]=np.nan
    ok=np.isfinite(G).astype(float);g=np.nan_to_num(G);g2=g*g
    called=ok@ok.T
    sq=g2@ok.T+ok@g2.T-2*g@g.T
    dist=np.divide(sq,4*called,out=np.full_like(sq,np.nan),where=called>=MIN_LOCI)
    np.fill_diagonal(dist,np.nan)
    assert np.nanmin(dist)>=-1e-10 and np.nanmax(dist)<=1+1e-10
    site=sites.set_index("site");labels=sorted(e.site.unique())
    j["minimum_joint_called_loci"]=int(called[np.triu_indices(len(e),1)].min())
    if not np.isfinite(dist[np.triu_indices(len(e),1)]).all():
        j["status"]="incomplete_genomic_pair_support";finish();return
    rows=[]
    for i,s in enumerate(labels):
        for t in labels[i+1:]:
            ix=np.flatnonzero(e.site.to_numpy()==s);iy=np.flatnonzero(e.site.to_numpy()==t)
            km=float(haversine(site.loc[s,["lat","lon"]].to_numpy(float),site.loc[t,["lat","lon"]].to_numpy(float)))
            rows.append({"site1":int(s),"site2":int(t),"geo_km":km,"log_geo":float(np.log1p(km)),
            "genomic_distance":float(dist[np.ix_(ix,iy)].mean()),"colour_gap":float(abs(site.loc[s,"black_fraction"]-site.loc[t,"black_fraction"])),
            "individual_pairs":len(ix)*len(iy)})
    r=pd.DataFrame(rows);r.to_csv(out/"field_genomic_site_pairs.csv",index=False)
    # Assess new-site pair prediction, not independent pair significance.
    folds=[]
    for s in labels:
        test=r[(r.site1==s)|(r.site2==s)];train=r[~((r.site1==s)|(r.site2==s))]
        a=fit_predict(train,test,["log_geo"]);b=fit_predict(train,test,["log_geo","genomic_distance"])
        if a is None or b is None:continue
        y=test.colour_gap.to_numpy()
        l0=float(np.mean((y-a)**2));l1=float(np.mean((y-b)**2))
        folds.append({"held_site":int(s),"test_pairs":len(test),"geography_mse":l0,"geography_genome_mse":l1,"gain":l0-l1})
    z=pd.DataFrame(folds);z.to_csv(out/"leave_one_site_out.csv",index=False)
    j.update(site_pairs=len(r),valid_folds=len(z),status="incomplete_fold_support")
    if len(z)==len(labels):
        j.update(status="descriptive_site_heldout_comparison",geography_mse=float(z.geography_mse.mean()),geography_genome_mse=float(z.geography_genome_mse.mean()),gain=float(z.gain.mean()),positive_folds=int((z.gain>0).sum()),
        mean_site_colour_gap=float(r.colour_gap.mean()),pearson_geo_genome=float(r.log_geo.corr(r.genomic_distance)),pearson_colour_genome=float(r.colour_gap.corr(r.genomic_distance)),
        note="No independent-site CI or p-value. Each pair appears in two overlapping evaluation folds; equal held site weighting. One-source, approximate field-record linkage only; no independent population-level inference.")
    finish()
if __name__=="__main__":main()
