#!/usr/bin/env python3
"""Aggregate two disjoint batches of actual, frozen single-reader AI scores.

Read original classifier status only after both visual score sets are frozen.
No human labels, no redefinition of eligibility, no individual source keys in
outputs. This is descriptive conditional agreement, not calibrated accuracy.
"""
import argparse,csv,hashlib,io,json,zipfile
from collections import Counter
from pathlib import Path

KEY_SHA="9b12c0873f77113c70b3255e4eb8c8452a1b0d7f74e80d747f90a8577fee6aee"
FORM_SHA="ea3d4a5f63b435e959185806841cee8beaa059784993f9794894c2057b16f127"
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
FIRST_INTAKE_SHA="2a0a0f68968270f60a077371d577255ff19e3a8a83bf12d5bf0748e034e530e3"
FIRST_SCORES_SHA="0f4ef34f9340b81bdafbe1c7ee785e7f0e92b4c7be0ca3279229f0dd8ca24e14"
COLOURS=("white","yellow_orange","red_pink","blue_purple")

def sha(b):return hashlib.sha256(b).hexdigest()

def member(z,name):
    n=[k for k in z.namelist() if Path(k).name==name]
    assert len(n)==1,(name,len(n))
    return z.read(n[0])

def authenticated(intake_path,scores_path,slots):
    raw=scores_path.read_bytes()
    s=json.loads(raw)
    digest=sha(intake_path.read_bytes())
    assert s["not_human_review"] is True and s["source_intake_zip_sha256"]==digest
    assert s["source_forms_sha256"]==FORM_SHA and s["source_photos_sha256"]==PHOTO_SHA
    if slots[0]==1:
        assert sha(raw)==FIRST_SCORES_SHA and digest==FIRST_INTAKE_SHA
    with zipfile.ZipFile(intake_path) as z:
        m=json.loads(member(z,"blind_manifest.json"))
        assert m["forms_sha256"]==FORM_SHA and m["photo_sha256"]==PHOTO_SHA
        assert m["slots"]==len(slots) and m["pages"]==s["contact_sheets"]
        assert sorted(m["allowed_licenses"])==["cc-by","cc0"]
        assert [x["slot"] for x in m["manifest"]]==slots
        for p in m["pages"]:
            assert sha(member(z,p["file"]))==p["sha256"]
        for r in m["manifest"]:
            if r["status"]=="image_acquired":
                names=[n for n in z.namelist() if "source_images/" in n and Path(n).stem==f"slot_{r['slot']:02d}"]
                assert len(names)==1 and sha(z.read(names[0]))==r["sha256"]
                assert r["license"] in ("cc-by","cc0") and r["attribution"]
    assert len(s["rows"])==len(slots)
    for r,p in zip(s["rows"],m["manifest"]):
        assert all(r[k]==p[k] for k in ("slot","blind_id","photo_id"))
        if p["status"]=="image_acquired":
            assert r["readable"] in (True,False) and r["confidence"] in ("low","medium","high")
            if r["readable"]:
                assert r["status"]=="readable" and r["petal_colour"] in COLOURS
            else:
                assert r["status"]=="unresolved_organ" and r["petal_colour"] is None
        else:
            assert r["readable"] is None and r["petal_colour"] is None
            if p["status"]=="license_not_eligible":
                assert r["status"]=="not_reviewed_license"
            else:
                assert r["status"]=="not_reviewed_unavailable"
    return list(zip(s["rows"],m["manifest"])),{"intake_sha256":digest,"score_sha256":sha(raw),
            "source_intake_run":s["source_intake_run"],"source_intake_status":m["image_status_counts"]}

def summarize(pairs,keys):
    counts={k:Counter({f:0 for f in ("slots","image_acquired","not_reviewed_license",
            "not_reviewed_unavailable","unresolved_organ","readable","colour_agreement",
            "colour_disagreement")}) for k in ("classified","unclassified")}
    confusion={c:{d:0 for d in COLOURS} for c in COLOURS}
    unclassified=Counter();review_status=Counter();licence=Counter()
    for r,m in pairs:
        k=keys[r["blind_id"]]
        assert int(k["photo_id"])==r["photo_id"]
        classified=k["original_classifiable"].lower()=="true"
        d=counts["classified" if classified else "unclassified"]
        d["slots"]+=1
        review_status[m["status"]]+=1
        licence[str(m.get("license") or "unknown")]+=1
        if m["status"]!="image_acquired":
            d["not_reviewed_license" if m["status"]=="license_not_eligible" else "not_reviewed_unavailable"]+=1
            continue
        d["image_acquired"]+=1
        if not r["readable"]:
            d["unresolved_organ"]+=1;continue
        d["readable"]+=1
        c=r["petal_colour"]
        if classified:
            lab=k["original_coarse_photo_label"];assert lab in COLOURS
            confusion[lab][c]+=1
            d["colour_agreement" if lab==c else "colour_disagreement"]+=1
        else:
            unclassified[c]+=1
    for k,d in counts.items():
        assert d["slots"]==d["image_acquired"]+d["not_reviewed_license"]+d["not_reviewed_unavailable"]
        assert d["image_acquired"]==d["readable"]+d["unresolved_organ"]
        if k=="classified":assert d["readable"]==d["colour_agreement"]+d["colour_disagreement"]
    return {"slots":len(pairs),"images_acquired":sum(x["image_acquired"] for x in counts.values()),
            "readable":sum(x["readable"] for x in counts.values()),"by_source_classifiability":counts,
            "original_vs_ai_colour_counts":confusion,
            "visually_readable_unclassified_colour_counts":dict(unclassified),
            "source_white_ai_nonwhite":sum(confusion["white"][d] for d in COLOURS if d!="white"),
            "source_nonwhite_ai_white":sum(confusion[c]["white"] for c in COLOURS if c!="white"),
            "image_status_counts":dict(review_status),"licence_counts":dict(licence)}

def main():
    p=argparse.ArgumentParser()
    for k in ("first-intake","first-scores","remaining-intake","remaining-scores","keys","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    first,meta1=authenticated(a.first_intake,a.first_scores,list(range(1,33)))
    remaining,meta2=authenticated(a.remaining_intake,a.remaining_scores,list(range(33,129)))
    # Neither batch's original source key is needed for the preceding gates.
    assert sha(a.keys.read_bytes())==KEY_SHA
    with zipfile.ZipFile(a.keys) as z:
        rows=list(csv.DictReader(io.StringIO(member(z,"UNBLIND_AFTER_HUMAN_REVIEWS_singles_key.csv").decode("utf8"))))
    keys={r["blind_id"]:r for r in rows}
    assert len(rows)==len(keys)==128
    assert Counter(r["original_classifiable"].lower() for r in rows)=={"true":64,"false":64}
    allrows=first+remaining
    assert len({r["photo_id"] for r,_ in allrows})==128
    assert {r["blind_id"] for r,_ in allrows}==set(keys)
    one=summarize(first,keys);two=summarize(remaining,keys);full=summarize(allrows,keys)
    # Recover the original frozen pilot before combining. Never re-score it.
    prior_path=Path(__file__).resolve().parents[2]/"results"/"fcp_blind_petal_AI_comparison_verified_20261202.json"
    prior=json.loads(prior_path.read_text())
    for k in ("slots","images_acquired","readable","original_vs_ai_colour_counts",
              "visually_readable_unclassified_colour_counts","source_white_ai_nonwhite","source_nonwhite_ai_white"):
        assert one[k]==prior[k],k
    for k,d in prior["by_source_classifiability"].items():
        for field,n in d.items():assert one["by_source_classifiability"][k][field]==n,(k,field)
    assert all(d["slots"]==64 for d in full["by_source_classifiability"].values())
    j={"stage":"complete fixed singleton queue, single-AI descriptive review",
       "source_form_sha256":FORM_SHA,"source_photo_sha256":PHOTO_SHA,"key_zip_sha256":KEY_SHA,
       "prior_32_reconstructed":True,"first_intake":meta1,"remaining_intake":meta2,
       "first_32":one,"remaining_96":two,"all_128":full,
       "scope":"Fixed original singleton queue, 64 per original classifiability stratum. Current CC0/CC BY copying gate unchanged; excluded slots never replaced. Actual contact sheet assessments frozen before each batch's source-label join. One AI visual reader, not independent human validation; later batch scored after aggregate first-batch results were known. Current photo versions may differ from historical source pixels. No population-wide accuracy, calibration, climate refit, pigment inference or p-values. Agreement conditional on source-classified, acquired and readable images; source failures can contain readable corollas. Original human review gate remains unchanged. Individual original labels are not disclosed."}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_BLIND_PETAL_ALL128_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
