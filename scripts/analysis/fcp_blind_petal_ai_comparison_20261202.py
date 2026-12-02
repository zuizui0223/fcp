#!/usr/bin/env python3
"""Compare frozen single-AI visual scores against the original source labels.

Keep the original investigator key out of the scoring stage. This is a
descriptive pilot with license-selected availability, not human validation
or a classifier calibration. No per-photo source key is printed or written.
"""
import argparse,csv,hashlib,io,json,zipfile
from collections import Counter
from pathlib import Path

INTAKE_SHA="2a0a0f68968270f60a077371d577255ff19e3a8a83bf12d5bf0748e034e530e3"
KEY_SHA="9b12c0873f77113c70b3255e4eb8c8452a1b0d7f74e80d747f90a8577fee6aee"
FORM_SHA="ea3d4a5f63b435e959185806841cee8beaa059784993f9794894c2057b16f127"
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
COLOURS=("white","yellow_orange","red_pink","blue_purple")

def sha(b):
    return hashlib.sha256(b).hexdigest()

def read_member(z,name):
    matches=[k for k in z.namelist() if Path(k).name==name]
    assert len(matches)==1,(name,len(matches))
    return z.read(matches[0])

def main():
    p=argparse.ArgumentParser()
    for k in ("intake","keys","scores","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.intake.read_bytes())==INTAKE_SHA
    assert sha(a.keys.read_bytes())==KEY_SHA
    scores=json.loads(a.scores.read_text())
    assert scores["not_human_review"] and scores["source_intake_run"]==46836949765
    assert scores["source_intake_zip_sha256"]==INTAKE_SHA
    assert scores["source_forms_sha256"]==FORM_SHA and scores["source_photos_sha256"]==PHOTO_SHA
    with zipfile.ZipFile(a.intake) as z:
        intake=json.loads(read_member(z,"blind_manifest.json"))
        assert intake["forms_sha256"]==FORM_SHA and intake["photo_sha256"]==PHOTO_SHA
        assert intake["slots"]==32 and intake["pages"]==scores["contact_sheets"]
        for q in intake["pages"]:
            assert sha(read_member(z,q["file"]))==q["sha256"]
        for q in intake["manifest"]:
            if q["status"]=="image_acquired":
                files=[n for n in z.namelist() if Path(n).stem==f"slot_{q['slot']:02d}" and "source_images" in n]
                assert len(files)==1
                assert sha(z.read(files[0]))==q["sha256"]
                assert q["license"] in ("cc-by","cc0") and q["attribution"]
    with zipfile.ZipFile(a.keys) as z:
        rows=list(csv.DictReader(io.StringIO(read_member(z,"UNBLIND_AFTER_HUMAN_REVIEWS_singles_key.csv").decode("utf8"))))
    keys={r["blind_id"]:r for r in rows}
    assert len(rows)==len(keys)==128
    assert Counter(r["original_classifiable"].lower() for r in rows)=={"true":64,"false":64}
    rs=scores["rows"];mi=intake["manifest"]
    assert len(rs)==len(mi)==32 and len({x["blind_id"] for x in rs})==32
    counts={}
    for name in ("classified","unclassified"):
        counts[name]={"slots":0,"image_acquired":0,"not_reviewed_license":0,"unresolved_organ":0,
                      "readable":0,"colour_agreement":0,"colour_disagreement":0}
    confusion={c:{d:0 for d in COLOURS} for c in COLOURS}
    visually_readable_unclassified=Counter()
    for r,m in zip(rs,mi):
        assert r["slot"]==m["slot"] and r["blind_id"]==m["blind_id"] and r["photo_id"]==m["photo_id"]
        k=keys[r["blind_id"]]
        assert int(k["photo_id"])==r["photo_id"]
        classified=k["original_classifiable"].lower()=="true"
        d=counts["classified" if classified else "unclassified"];d["slots"]+=1
        if m["status"]!="image_acquired":
            assert r["status"]=="not_reviewed_license" and r["readable"] is None and r["petal_colour"] is None
            d["not_reviewed_license"]+=1
            continue
        d["image_acquired"]+=1
        if not r["readable"]:
            assert r["status"]=="unresolved_organ" and r["petal_colour"] is None
            d["unresolved_organ"]+=1
            continue
        assert r["status"]=="readable" and r["petal_colour"] in COLOURS
        d["readable"]+=1
        if classified:
            lab=k["original_coarse_photo_label"];assert lab in COLOURS
            c=r["petal_colour"];confusion[lab][c]+=1
            d["colour_agreement" if lab==c else "colour_disagreement"]+=1
        else:
            visually_readable_unclassified[r["petal_colour"]]+=1
    assert sum(v["image_acquired"] for v in counts.values())==6
    assert sum(v["readable"] for v in counts.values())==3
    assert sum(v["slots"] for v in counts.values())==32
    c=counts["classified"]
    assert c["colour_agreement"]+c["colour_disagreement"]==c["readable"]
    result={"stage":"frozen single-AI visual pilot unblinded","score_sha256":sha(a.scores.read_bytes()),
            "intake_zip_sha256":INTAKE_SHA,"investigator_key_zip_sha256":KEY_SHA,
            "source_intake_run":46836949765,"source_scores_frozen_commit":"eedbbd84993f8ba8ac9db6470b4705992df3122e",
            "slots":32,"images_acquired":6,"readable":3,
            "by_source_classifiability":counts,"original_vs_ai_colour_counts":confusion,
            "visually_readable_unclassified_colour_counts":dict(visually_readable_unclassified),
            "source_white_ai_nonwhite":sum(confusion["white"][d] for d in COLOURS if d!="white"),
            "source_nonwhite_ai_white":sum(confusion[c]["white"] for c in COLOURS if c!="white"),
            "scope":"Exact frozen prior reviewer A singleton slots, only currently CC BY/CC0 copying eligible; 26 license-excluded, three of six images organ-unresolved. One AI reader, actual contact sheet pixels, not independent human adjudication. No individual-level ground truth or quantitative global error estimate. No spatial or climatic refit; no inferential p-values. Counts conditional on acquired and readable images. Per-photo investigator labels withheld from the receipt to preserve the separate human review."}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_BLIND_PETAL_COMPARISON_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
