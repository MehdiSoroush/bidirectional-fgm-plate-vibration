"""Strict repeat comparison against the reviewed tracked output inventory."""
import argparse
import json
from pathlib import Path
import numpy as np
from PIL import Image
from qualify_generated_results import EXPECTED, SPATIAL, inventory, sha, compare_csv


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("reference","candidate","report"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    a,b=args.reference,args.candidate
    assert set(inventory(a/"results"))==set(inventory(b/"results"))==EXPECTED
    details=[]
    for name in sorted({"results/"+p for p in EXPECTED}|{SPATIAL}):
        old,new=a/name,b/name
        item={"path":name,"reference_sha256":sha(old),"candidate_sha256":sha(new)}
        if name.endswith(".csv"):
            c=compare_csv(old,new)
            item.update(c)
            item["status"]="numeric_review_required" if c["flags"] else ("byte_identical" if sha(old)==sha(new) else "within_criteria")
        elif sha(old)==sha(new):
            item["status"]="byte_identical"
        elif name.endswith(".png"):
            with Image.open(old) as i, Image.open(new) as j:
                x,y=np.asarray(i.convert("RGBA")),np.asarray(j.convert("RGBA"))
            item["reference_shape"]=list(x.shape)
            item["candidate_shape"]=list(y.shape)
            if x.shape==y.shape:
                item["changed_pixels"]=int(np.count_nonzero(np.any(x!=y,axis=2)))
                item["max_channel_difference"]=int(np.abs(x.astype(np.int16)-y.astype(np.int16)).max())
            item["status"]="pixel_identical" if item.get("changed_pixels")==0 else "visual_review_required"
        else:
            item["status"]="visual_review_required"
        details.append(item)
    counts={s:sum(e["status"]==s for e in details) for s in sorted({e["status"] for e in details})}
    args.report.write_text(json.dumps({"files":details,"counts":counts},indent=2,allow_nan=False)+"\n")
    print("Tracked output qualification:",counts)
    assert set(counts)<={"byte_identical","within_criteria","pixel_identical"},counts


if __name__=="__main__":
    main()
