#!/usr/bin/env python3
"""Descriptive spectral change alignment and pigment proxy ratios from verified source receipt."""
import argparse
import hashlib
import json
from pathlib import Path
import math
from statistics import mean

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def rms(a): return math.sqrt(dot(a,a)/len(a))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    b=a.source.read_bytes()
    j=json.loads(b)
    assert j["run_id"]==47207974757
    assert j["publisher_only_complete_spectra"]==2
    assert j["completed_rows"]==77
    shape={}
    for name,q in j["publisher_completed_four_part_secondary"].items():
        d=q["signed_mean_difference_by_part"]
        parts=[d[k] for k in ("centre_petal_lobe","lower_side_petal_lobe","upper_side_petal_lobe")]
        l=list(map(mean,zip(*parts)))
        t=d["throat"]
        assert len(t)==len(l)==31 and dot(l,l)>0 and dot(t,t)>0
        scale=dot(t,l)/dot(l,l)
        shape[name]=dict(red_n=q["red_complete_plants"],yellow_n=q["yellow_complete_plants"],
                        cosine=dot(t,l)/math.sqrt(dot(l,l)*dot(t,t)),projection_amplitude=scale,
                        lobe_mean_vector_rms=rms(l),throat_vector_rms=rms(t),
                        projection_residual_rms=rms([v-scale*x for v,x in zip(t,l)]),
                        projection_squared_fraction=dot(t,l)**2/(dot(l,l)*dot(t,t)))
    src=j["whole_corolla_total_pigment_source_rows"]
    header=next(x["values"] for x in src if x["row"]==28)
    g={}
    for row in src:
        if not 29<=row["row"]<=48:continue
        d=dict(zip(header,row["values"]))
        mass=float(d["avg_mass_cor_g"])
        anth=2*float(d["a525_dilBy2"])
        caro=5*float(d["c450_dilBy5"])
        assert mass>0 and anth>=0 and caro>=0
        g.setdefault(d["line"],[]).append(dict(anth=anth/mass,caro=caro/mass,anth_raw=anth,caro_raw=caro))
    assert set(g)=={"McR","McY","MvR","MvY"}
    assert all(len(v)==5 for v in g.values())
    vals={k:{"n":len(v),**{key:mean(x[key] for x in v) for key in v[0]}} for k,v in g.items()}
    ratios={k:{key:vals[k+"Y"][key]/vals[k+"R"][key] for key in ("anth","caro","anth_raw","caro_raw")} for k in ("Mc","Mv")}
    result={"stage":"Post hoc descriptive spectral shape alignment and dilution/mass-adjusted absorbance ratios",
            "source_receipt_sha256":hashlib.sha256(b).hexdigest(),"source_run_id":j["run_id"],
            "spectral_shape":shape,"whole_corolla_proxy_line_means":vals,"yellow_over_red_absorbance_ratios":ratios,
            "scope":"Same observed line means at 400–700 nm. The lobe vector is the mean of three signed difference vectors; its RMS is not the mean of three RMS values. Projection uses uncentered cosine and least-squares amplitude with no intercept. Squared projection fraction is geometric, not causal explained variance. No significance or population generalization from this derived descriptive analysis. Pigment proxies use consistently diluted A525 and A450 columns with factors 2 and 5, respectively, divided by source mean fresh corolla mass per line. Fixed dilution factors cancel within pigment ratios. These are optical proxies, not molar quantities or comparable anthocyanin/carotenoid units. No summing or estimating metabolic cost. Source authors' methods: 10.1038/s41467-025-57639-3. Mc red throat is available in only two plants. No missing spectra imputed."}
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,allow_nan=False))
if __name__=="__main__":main()
