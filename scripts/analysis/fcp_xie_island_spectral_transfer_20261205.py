#!/usr/bin/env python3
"""Checksum-gated conditional network prediction; synthetic tests are not empirical evidence."""
import argparse, io, json, re, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy.optimize import minimize
from scipy.special import logsumexp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"data"))
from fcp_acquire_xie_colour_network_20261204 import unpack_public_archive

MIN_PLANTS=3
MIN_BEES=3
MIN_EVENTS=20
MIN_ISLANDS=20
MIN_TRAIN_BEE_EVENTS=10
PENALTY=10.
PC_DIM=3
MAX_BYTES=20_000_000

def clean(x):
    return str(x).strip() if x is not None else ""

def read_sheet(b, required, kind):
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    found=[]
    for sheet in w:
        rows=sheet.iter_rows(values_only=True)
        header=next(rows,())
        h=[clean(x) for x in header]
        keys=[x.lower() for x in h]
        if set(required)<=set(keys):
            assert len([x for x in keys if x])==len(set(x for x in keys if x)),("duplicate header",kind)
            out=[dict(zip(keys,r)) for r in rows if any(x is not None and clean(x)!="" for x in r)]
            found.append((sheet.title,h,out))
    w.close()
    assert len(found)==1,("ambiguous/missing documented worksheet",kind,[x[0] for x in found])
    return found[0]

def load_spectra(b):
    _,h,rows=read_sheet(b,["wavelength"],"spectra")
    names=[x.upper() for x in h if re.fullmatch(r"PL[0-9]+",x,re.I)]
    assert len(names)==len(set(names))==98 and set(names)=={f"PL{i}" for i in range(1,99)},("spectral IDs",names)
    names=sorted(names,key=lambda x:int(x[2:]))
    wave=np.array([float(r["wavelength"]) for r in rows])
    order=np.argsort(wave);wave=wave[order]
    assert np.isfinite(wave).all() and (np.diff(wave)>0).all()
    grid=np.arange(300.,701.,5.)
    assert wave.min()<=grid[0] and wave.max()>=grid[-1] and np.max(np.diff(wave[(wave>=300)&(wave<=700)]))<=5.01
    spectra=[]
    for n in names:
        s=np.array([float(r[n.lower()]) for r in rows])[order]
        assert np.isfinite(s).all(),("missing spectrum",n)
        spectra.append(np.interp(grid,wave,s))
    return names,np.stack(spectra),{"wavelength_count":len(wave),"range_nm":[float(wave.min()),float(wave.max())],
        "spectral_grid_nm":grid.tolist(),"plants":len(names)}

def load_network(b,plant_names):
    records=[];sites=[];meta=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        members=[x for x in z.infolist() if not x.is_dir() and not x.filename.startswith("__MACOSX/") and x.filename.lower().endswith(".xlsx") and not Path(x.filename).name.startswith("~$")]
        assert len(members)==42 and sum(x.file_size for x in members)<MAX_BYTES,("network workbook inventory",len(members))
        for item in sorted(members,key=lambda x:x.filename):
            _,_,rows=read_sheet(z.read(item),["island","number","plants","bees"],item.filename)
            assert rows,("empty site workbook",item.filename)
            values={clean(r["island"]) for r in rows}
            assert len(values)==1 and "" not in values,("ambiguous site",item.filename,sorted(values))
            site=next(iter(values))
            # Pooled mainland is excluded, not an independent island.
            mainland=bool(re.search(r"main[\s_-]*land|大陆|陸地|大陸",site+" "+item.filename,re.I))
            sites.append((site,mainland))
            for r in rows:
                p=clean(r["plants"]).upper();bee=clean(r["bees"])
                assert p in plant_names and bee,("unknown ID",site,p,bee)
                n=float(r["number"])
                assert np.isfinite(n) and n>=0 and n==int(n),("noninteger visit count",site,n)
                if n>0:records.append((site,p,bee,int(n),mainland))
            meta.append({"file":item.filename,"site":site,"mainland":mainland,"source_rows":len(rows)})
    assert len({s for s,_ in sites})==42 and sum(x[1] for x in sites)==1,("site mapping unresolved",meta)
    d=pd.DataFrame(records,columns=["site","plant","bee","count","mainland"])
    d=d.groupby(["site","plant","bee","mainland"],as_index=False,sort=True)["count"].sum()
    audit={"workbooks":meta,"visits":int(d["count"].sum()),"visited_plants":int(d.plant.nunique()),
        "bee_codes":int(d.bee.nunique()),"site_pair_types":len(d)}
    print("FCP_XIE_NETWORK_RECONSTRUCTED",json.dumps(audit,ensure_ascii=False),flush=True)
    # Reconcile source counts to the original published study before estimation.
    assert audit["visits"]==7954 and audit["visited_plants"]==96 and audit["bee_codes"]==90,("published totals differ; inspect source scope",audit)
    return d,audit

def ipf(logw,r,c):
    r=np.asarray(r,float);c=np.asarray(c,float);w=np.asarray(logw,float)
    assert w.shape==(len(r),len(c)) and (r>0).all() and (c>0).all()
    assert np.isclose(r.sum(),c.sum())
    u=np.zeros(len(r));v=np.zeros(len(c))
    for _ in range(1500):
        u=np.log(r)-logsumexp(w+v[None,:],axis=1)
        v=np.log(c)-logsumexp(w+u[:,None],axis=0)
        l=w+u[:,None]+v[None,:]
        e=np.exp(l)
        err=np.max(np.abs(e.sum(1)-r)/np.maximum(1,r))
        if err<1e-9:
            assert np.allclose(e.sum(0),c,rtol=1e-9,atol=1e-9)
            return e,l
    raise RuntimeError("IPF convergence failure; do not silently alter margins")

def pca_train(spectra,train_ids):
    a=spectra[train_ids]
    mu=a.mean(axis=0)
    _,s,v=np.linalg.svd(a-mu,full_matrices=False)
    assert len(s)>=PC_DIM and s[PC_DIM-1]>1e-12,("training spectra rank",s.tolist())
    allpc=(spectra-mu)@v[:PC_DIM].T
    sd=allpc[train_ids].std(axis=0)
    assert (sd>0).all()
    return allpc/sd

def site_tables(d,names):
    bees=sorted(d.bee.unique());pidx={p:i for i,p in enumerate(names)};bidx={b:i for i,b in enumerate(bees)}
    tables=[]
    for site,g in d.loc[~d.mainland].groupby("site",sort=True):
        pp=sorted(set(g.plant));bb=sorted(set(g.bee))
        y=g.pivot(index="plant",columns="bee",values="count").reindex(index=pp,columns=bb).fillna(0).to_numpy(float)
        assert np.all(y.sum(0)>0) and np.all(y.sum(1)>0)
        tables.append({"site":site,"p":np.array([pidx[x] for x in pp]),"b":np.array([bidx[x] for x in bb]),"y":y,
            "eligible":len(pp)>=MIN_PLANTS and len(bb)>=MIN_BEES and y.sum()>=MIN_EVENTS})
    assert len(tables)==41
    return tables,bees

def identity_prior(train,np_,nb):
    obs=np.zeros((np_,nb));expected=np.zeros_like(obs)
    for t in train:
        y=t["y"];ix=np.ix_(t["p"],t["b"])
        obs[ix]+=y;expected[ix]+=np.outer(y.sum(1),y.sum(0))/y.sum()
    # Fixed shrinkage; no outcome-dependent tuning or held-out counts.
    return np.log((obs+1)/(expected+1)),obs.sum(0)

def fit(train,features,offset,nb,active):
    active=np.asarray(active,bool);active_ids=np.flatnonzero(active)
    if not len(active_ids):raise ValueError("no training bee support")
    def objective(v):
        beta=np.zeros((nb,PC_DIM));beta[active_ids]=v.reshape(len(active_ids),PC_DIM)
        value=.5*PENALTY*np.sum(v*v);grad=PENALTY*beta
        for t in train:
            p,b,y=t["p"],t["b"],t["y"]
            f=features[p];logw=offset[np.ix_(p,b)]+f@beta[b].T
            e,l=ipf(logw,y.sum(1),y.sum(0))
            value-=float((y*l).sum())
            grad[b]+=(e-y).T@f
        return value,grad[active_ids].ravel()
    opt=minimize(objective,np.zeros(len(active_ids)*PC_DIM),jac=True,method="L-BFGS-B",
                 bounds=[(-3.,3.)]*(len(active_ids)*PC_DIM),options={"maxiter":250,"ftol":1e-10,"gtol":1e-6})
    assert opt.success,("spectral optimization failure",str(opt.message))
    beta=np.zeros((nb,PC_DIM));beta[active_ids]=opt.x.reshape(len(active_ids),PC_DIM)
    return beta,int(opt.nit)

def loss(y,logw):
    e,l=ipf(logw,y.sum(1),y.sum(0))
    # Conditional reconstruction: heldout plant and bee visit totals supplied.
    # Conditional multinomial cross entropy per recorded visit.
    return float(-(y*(l-np.log(y.sum(1))[:,None])).sum()/y.sum())

def transfer(tables,spectra,bees):
    t=[x for x in tables if x["eligible"]]
    support={"all_islands":len(tables),"eligible_islands":len(t),
        "eligible_events":int(sum(x["y"].sum() for x in t))}
    if len(t)<MIN_ISLANDS:return [],{"status":"insufficient_island_support","support":support}
    np_=len(spectra);nb=len(bees);rows=[]
    for held in t:
        train=[x for x in t if x["site"]!=held["site"]]
        ids=np.unique(np.concatenate([x["p"] for x in train]))
        features=pca_train(spectra,ids)
        identity,events=identity_prior(train,np_,nb);active=events>=MIN_TRAIN_BEE_EVENTS
        zero=np.zeros_like(identity)
        beta,nit=fit(train,features,zero,nb,active)
        gamma,nit2=fit(train,features,identity,nb,active)
        p,b,y=held["p"],held["b"],held["y"];f=features[p]
        base=zero[np.ix_(p,b)];prior=identity[np.ix_(p,b)]
        a=loss(y,base);s=loss(y,f@beta[b].T)
        i=loss(y,prior);c=loss(y,prior+f@gamma[b].T)
        r={"site":held["site"],"plants":len(p),"bees":len(b),"events":int(y.sum()),
           "training_islands":len(train),"active_training_bees":int(active.sum()),
           "unseen_plant_count":int((~np.isin(p,ids)).sum()),"inactive_bee_event_fraction":float(y[:,~active[b]].sum()/y.sum()),
           "margin_only":a,"spectra":s,"identity":i,"identity_plus_spectra":c,
           "spectral_gain":a-s,"spectral_increment_over_identity":i-c,"iterations":nit,"iterations_identity":nit2}
        rows.append(r)
    a=pd.DataFrame(rows)
    return rows,{"status":"estimable_exploratory","support":support,
        "equal_island_mean":{k:float(a[k].mean()) for k in ["margin_only","spectra","identity","identity_plus_spectra","spectral_gain","spectral_increment_over_identity"]},
        "positive_islands":{k:int((a[k]>0).sum()) for k in ["spectral_gain","spectral_increment_over_identity"]}}

def selftest():
    rng=np.random.default_rng(7021)
    r=np.array([10.,20.,30.]);c=np.array([20.,15.,25.])
    e,_=ipf(np.zeros((3,3)),r,c)
    assert np.allclose(e,np.outer(r,c)/r.sum())
    e,_=ipf(rng.normal(size=(3,3)),r,c)
    assert np.allclose(e.sum(1),r) and np.allclose(e.sum(0),c)
    # Construct counts whose correct conditional spectral signal is known.
    f=rng.normal(size=(6,PC_DIM));true=np.array([[.8,0.,0.],[-.8,0.,0.],[0.,.5,0.]])
    e,_=ipf(f@true.T,np.repeat(100.,6),np.repeat(200.,3))
    t={"p":np.arange(6),"b":np.arange(3),"y":e}
    beta,_=fit([t,t],f,np.zeros((6,3)),3,np.ones(3,bool))
    assert loss(e,f@beta.T)<loss(e,np.zeros((6,3)))
    x=np.array([[.5,0,0],[.2,0,0],[.1,.5,0],[-.4,.3,.5],[1.,1.,1.],[-.7,-1.,2.]])
    assert np.isfinite(pca_train(x,np.arange(6))).all()
    print("FCP_XIE_SPECTRAL_TRANSFER_SYNTHETIC_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--archive",type=Path);p.add_argument("--out",type=Path);a=p.parse_args()
    selftest()
    if a.self_test:return
    assert a.archive is not None and a.out is not None
    assert a.archive.stat().st_size<=MAX_BYTES
    source,data=unpack_public_archive(a.archive.read_bytes(),"user-supplied official v4 archive")
    names,spectra,sc=load_spectra(data["flower_color_reflectance_spectra.xlsx"])
    d,nc=load_network(data["plant_bee_interactions_on_islands.zip"],set(names))
    tables,bees=site_tables(d,names)
    rows,res=transfer(tables,spectra,bees)
    a.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(a.out/"heldout_island_scores.csv",index=False)
    pd.DataFrame([{"site":x["site"],"plants":len(x["p"]),"bees":len(x["b"]),"events":int(x["y"].sum()),"eligible":bool(x["eligible"])} for x in tables]).to_csv(a.out/"island_coverage.csv",index=False)
    j={"source":source,"spectral_coverage":sc,"network_coverage":nc,"result":res,
       "scope":"Conditional network reconstruction given held-out visit margins, not prospective visit counts. Raw reflectance PCs, not pollinator vision or individual morphs. Leave island out; ridge-regularized bee-specific associations; identity prior sensitivity; equal island weights. One reservoir, not global geographic replication. Observed visits are not preference relative to independently measured resource availability, effective pollination or selection. No FCP manuscript change."}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_XIE_SPECTRAL_TRANSFER_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
